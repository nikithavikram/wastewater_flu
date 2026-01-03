
set.seed(42)

print_header <- function(text) {
  cat(paste(rep("=", 70), collapse=""), "\n")
  cat(text, "\n")
  cat(paste(rep("=", 70), collapse=""), "\n\n")
}

# State mapping
state_mapping <- data.frame(
  State_Name = c("Alabama", "Alaska", "Arizona", "Arkansas", "California",
                 "Colorado", "Connecticut", "Delaware", "District of Columbia", 
                 "Florida", "Georgia", "Hawaii", "Idaho", "Illinois", "Indiana",
                 "Iowa", "Kansas", "Kentucky", "Louisiana", "Maine", "Maryland",
                 "Massachusetts", "Michigan", "Minnesota", "Mississippi", "Missouri",
                 "Montana", "Nebraska", "Nevada", "New Hampshire", "New Jersey",
                 "New Mexico", "New York", "North Carolina", "North Dakota", "Ohio",
                 "Oklahoma", "Oregon", "Pennsylvania", "Rhode Island", "South Carolina",
                 "South Dakota", "Tennessee", "Texas", "Utah", "Vermont", "Virginia",
                 "Washington", "West Virginia", "Wisconsin", "Wyoming"),
  State_Abbrev = c("AL", "AK", "AZ", "AR", "CA", "CO", "CT", "DE", "DC", "FL",
                   "GA", "HI", "ID", "IL", "IN", "IA", "KS", "KY", "LA", "ME",
                   "MD", "MA", "MI", "MN", "MS", "MO", "MT", "NE", "NV", "NH",
                   "NJ", "NM", "NY", "NC", "ND", "OH", "OK", "OR", "PA", "RI",
                   "SC", "SD", "TN", "TX", "UT", "VT", "VA", "WA", "WV", "WI", "WY"),
  stringsAsFactors = FALSE
)

# ============================================================================
# STEP 1: LOAD AND CLEAN DATA
# ============================================================================

print_header("STEP 1: Loading and Cleaning Data")

wastewater_state <- read.csv("nwssfluastateactivitylevelDL.csv", stringsAsFactors = FALSE)
hospital_data <- read.csv("Weekly_Hospital_Respiratory_Data_(HRD)_Metrics_by_Jurisdiction,_National_Healthcare_Safety_Network_(NHSN)_(Historical)_20260102.csv",
                          stringsAsFactors = FALSE)

# Clean wastewater data
wastewater_clean <- data.frame(
  Date = as.Date(wastewater_state$Week_Ending_Date),
  State_Name = wastewater_state$State.Territory,
  Wastewater_Flu_Level = as.numeric(wastewater_state$State.Territory_WVAL)
)
wastewater_clean <- merge(wastewater_clean, state_mapping, by = "State_Name", all.x = TRUE)
wastewater_clean <- wastewater_clean[!is.na(wastewater_clean$State_Abbrev) & 
                                       !is.na(wastewater_clean$Wastewater_Flu_Level), ]
wastewater_clean <- wastewater_clean[!duplicated(paste(wastewater_clean$Date, wastewater_clean$State_Abbrev)), ]

# Clean hospital data - Total Hospitalized = Regular + ICU
hospital_state <- hospital_data[hospital_data$Geographic.aggregation != "USA", ]
parse_num <- function(x) as.numeric(gsub(",", "", x))

hospital_clean <- data.frame(
  Date = as.Date(hospital_state$Week.Ending.Date),
  State_Abbrev = hospital_state$Geographic.aggregation,
  Flu_Regular = parse_num(hospital_state$Total.Patients.Hospitalized.with.Influenza),
  Flu_ICU = parse_num(hospital_state$Total.ICU.Patients.Hospitalized.with.Influenza)
)
hospital_clean$Flu_Total_Hospitalized <- hospital_clean$Flu_Regular + hospital_clean$Flu_ICU
hospital_clean <- hospital_clean[!is.na(hospital_clean$Flu_Total_Hospitalized), ]

# Merge and filter to 2024-2025
merged_data <- merge(wastewater_clean[, c("Date", "State_Abbrev", "Wastewater_Flu_Level")], 
                     hospital_clean[, c("Date", "State_Abbrev", "Flu_Total_Hospitalized")], 
                     by = c("Date", "State_Abbrev"))

analysis_data <- merged_data[merged_data$Date >= as.Date("2024-01-01") & 
                               merged_data$Date <= as.Date("2025-12-31"), ]
analysis_data <- analysis_data[order(analysis_data$State_Abbrev, analysis_data$Date), ]

cat("Data Summary:\n")
cat("  Total observations:", nrow(analysis_data), "\n")
cat("  States:", length(unique(analysis_data$State_Abbrev)), "\n")
cat("  Date range:", as.character(min(analysis_data$Date)), "to", 
    as.character(max(analysis_data$Date)), "\n")
cat("  Metric: Total Patients Hospitalized with Influenza (Regular + ICU)\n\n")
print(head(analysis_data, n = 10))
write.csv(head(analysis_data, n = 10), "merged_data.csv", row.names = FALSE)
write.csv(analysis_data, "merged_data_full.csv", row.names = FALSE)


# ============================================================================
# STEP 2: CREATE 1-WEEK AND 2-WEEK LAGGED DATA
# ============================================================================

print_header("STEP 2: Creating Lagged Datasets")

# Function to create lagged data
create_lagged_data <- function(data, lag_weeks) {
  lagged_data <- data.frame()
  for (state in unique(data$State_Abbrev)) {
    state_data <- data[data$State_Abbrev == state, ]
    state_data <- state_data[order(state_data$Date), ]
    n <- nrow(state_data)
    if (n > lag_weeks) {
      state_lagged <- data.frame(
        Date = state_data$Date[(lag_weeks + 1):n],
        State_Abbrev = state_data$State_Abbrev[(lag_weeks + 1):n],
        Wastewater_Lagged = state_data$Wastewater_Flu_Level[1:(n - lag_weeks)],
        Flu_Total_Hospitalized = state_data$Flu_Total_Hospitalized[(lag_weeks + 1):n]
      )
      lagged_data <- rbind(lagged_data, state_lagged)
    }
  }
  return(lagged_data)
}

lag1_data <- create_lagged_data(analysis_data, 1)
lag2_data <- create_lagged_data(analysis_data, 2)

cat("1-Week Lag Data:", nrow(lag1_data), "observations\n")
cat("2-Week Lag Data:", nrow(lag2_data), "observations\n\n")

print(head(lag1_data, n = 10))
print(head(lag2_data, n = 10))

write.csv(head(lag1_data, n = 10), "one_week_lag_data.csv", row.names = FALSE)
write.csv(head(lag2_data, n = 10), "two_week_lag_data.csv", row.names = FALSE)


# ============================================================================
# STEP 3: CALCULATE STATE-BY-STATE CORRELATIONS
# ============================================================================

print_header("STEP 3: State-by-State Correlation Analysis")

# Function to calculate correlations by state
calc_state_correlations <- function(data) {
  results <- data.frame(State = character(), N = integer(), 
                        Pearson_r = numeric(), P_value = numeric(),
                        stringsAsFactors = FALSE)
  for (state in unique(data$State_Abbrev)) {
    state_data <- data[data$State_Abbrev == state, ]
    if (nrow(state_data) >= 5 && sd(state_data$Wastewater_Lagged) > 0 &&
        sd(state_data$Flu_Total_Hospitalized) > 0) {
      test <- cor.test(state_data$Wastewater_Lagged, state_data$Flu_Total_Hospitalized)
      results <- rbind(results, data.frame(
        State = state, 
        N = nrow(state_data), 
        Pearson_r = round(test$estimate, 4),
        P_value = test$p.value))
    }
  }
  return(results[order(-results$Pearson_r), ])
}

cor_lag1 <- calc_state_correlations(lag1_data)
cor_lag2 <- calc_state_correlations(lag2_data)

# ============================================================================
# TABLE 1: 1-WEEK LAG CORRELATIONS
# ============================================================================

print_header("TABLE 1: 1-Week Lag Correlations by State")
cat("(Wastewater from 1 week prior predicting current hospitalizations)\n\n")

print(cor_lag1)
write.csv(cor_lag1, "one_week_lag_cor.csv", row.names = FALSE)

cat("\n")
cat("SUMMARY - 1-Week Lag:\n")
cat("  States analyzed:", nrow(cor_lag1), "\n")
cat("  Mean correlation: r =", round(mean(cor_lag1$Pearson_r), 3), "\n")
cat("  Median correlation: r =", round(median(cor_lag1$Pearson_r), 3), "\n")
cat("  States with r > 0.7:", sum(cor_lag1$Pearson_r > 0.7), "of", nrow(cor_lag1), 
    "(", round(100*sum(cor_lag1$Pearson_r > 0.7)/nrow(cor_lag1), 0), "%)\n")
cat("  States with r > 0.9:", sum(cor_lag1$Pearson_r > 0.9), "of", nrow(cor_lag1), "\n\n")

# ============================================================================
# TABLE 2: 2-WEEK LAG CORRELATIONS
# ============================================================================

print_header("TABLE 2: 2-Week Lag Correlations by State")
cat("(Wastewater from 2 weeks prior predicting current hospitalizations)\n\n")

print(cor_lag2)
write.csv(cor_lag2, "two_week_lag_cor.csv", row.names = FALSE)

cat("\n")
cat("SUMMARY - 2-Week Lag:\n")
cat("  States analyzed:", nrow(cor_lag2), "\n")
cat("  Mean correlation: r =", round(mean(cor_lag2$Pearson_r), 3), "\n")
cat("  Median correlation: r =", round(median(cor_lag2$Pearson_r), 3), "\n")
cat("  States with r > 0.7:", sum(cor_lag2$Pearson_r > 0.7), "of", nrow(cor_lag2),
    "(", round(100*sum(cor_lag2$Pearson_r > 0.7)/nrow(cor_lag2), 0), "%)\n")
cat("  States with r > 0.9:", sum(cor_lag2$Pearson_r > 0.9), "of", nrow(cor_lag2), "\n\n")

# ============================================================================
# STEP 4: COMPARISON
# ============================================================================

print_header("STEP 4: Comparison - 1-Week vs 2-Week Lag")

comparison <- merge(cor_lag1[, c("State", "Pearson_r")], 
                    cor_lag2[, c("State", "Pearson_r")],
                    by = "State", suffixes = c("_1wk", "_2wk"))
comparison$Better_Lag <- ifelse(comparison$Pearson_r_1wk > comparison$Pearson_r_2wk, "1-week", "2-week")

cat("States where 1-week lag is better:", sum(comparison$Better_Lag == "1-week"), "\n")
cat("States where 2-week lag is better:", sum(comparison$Better_Lag == "2-week"), "\n\n")

cat("Overall Comparison:\n")
cat("  1-Week Lag Mean r:", round(mean(cor_lag1$Pearson_r), 3), "\n")
cat("  2-Week Lag Mean r:", round(mean(cor_lag2$Pearson_r), 3), "\n\n")

# ============================================================================
# STEP 5: CREATE VISUALIZATIONS
# ============================================================================

print_header("STEP 5: Creating Visualizations")

# --- GRAPH 1: 1-Week Lag ---



# NJ scatter plot
png("nj_1week_lag.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))

nj_lag1 <- lag1_data[lag1_data$State_Abbrev == "NJ", ]
nj_r1 <- round(cor(nj_lag1$Wastewater_Lagged, nj_lag1$Flu_Total_Hospitalized), 3)

plot(nj_lag1$Wastewater_Lagged, nj_lag1$Flu_Total_Hospitalized,
     main = "New Jersey: 1-Week Lag Prediction",
     sub = paste("Pearson r =", nj_r1),
     xlab = "Wastewater Flu Level (1 Week Prior)",
     ylab = "Total Flu Patients Hospitalized",
     pch = 19, col = rgb(0.27, 0.51, 0.71, 0.7), cex = 1.5)
abline(lm(Flu_Total_Hospitalized ~ Wastewater_Lagged, data = nj_lag1), col = "red", lwd = 2)
grid()

dev.off()
cat("Saved: nj_1week_lag.png\n")
# Georgia scatter plot
png("ga_1week_lag.png", width = 1400, height = 600, res = 120)
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
ga_lag1 <- lag1_data[lag1_data$State_Abbrev == "GA", ]
ga_r1 <- round(cor(ga_lag1$Wastewater_Lagged, ga_lag1$Flu_Total_Hospitalized), 3)

plot(ga_lag1$Wastewater_Lagged, ga_lag1$Flu_Total_Hospitalized,
     main = "Georgia: 1-Week Lag Prediction",
     sub = paste("Pearson r =", ga_r1),
     xlab = "Wastewater Flu Level (1 Week Prior)",
     ylab = "Total Flu Patients Hospitalized",
     pch = 19, col = rgb(0.27, 0.51, 0.71, 0.7), cex = 1.5)
abline(lm(Flu_Total_Hospitalized ~ Wastewater_Lagged, data = ga_lag1), col = "red", lwd = 2)
grid()

dev.off()
cat("Saved: ga_1week_lag.png\n")

# --- GRAPH 2: 2-Week Lag ---


# Californis scatter plot
png("ca_2week_lag.png", width = 1400, height = 600, res = 120)
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
ca_lag2 <- lag2_data[lag2_data$State_Abbrev == "CA", ]
ca_r2 <- round(cor(ca_lag2$Wastewater_Lagged, ca_lag2$Flu_Total_Hospitalized), 3)

plot(ca_lag2$Wastewater_Lagged, ca_lag2$Flu_Total_Hospitalized,
     main = "California: 2-Week Lag Prediction",
     sub = paste("Pearson r =", ga_r2),
     xlab = "Wastewater Flu Level (2 Weeks Prior)",
     ylab = "Total Flu Patients Hospitalized",
     pch = 19, col = rgb(0.85, 0.55, 0.13, 0.7), cex = 1.5)
abline(lm(Flu_Total_Hospitalized ~ Wastewater_Lagged, data = ca_lag2), col = "red", lwd = 2)
grid()

dev.off()
cat("Saved: ca_2week_lag.png\n\n")

# Georgia scatter plot
png("ga_2week_lag.png", width = 1400, height = 600, res = 120)
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
ga_lag2 <- lag2_data[lag2_data$State_Abbrev == "GA", ]
ga_r2 <- round(cor(ga_lag2$Wastewater_Lagged, ga_lag2$Flu_Total_Hospitalized), 3)

plot(ga_lag2$Wastewater_Lagged, ga_lag2$Flu_Total_Hospitalized,
     main = "Georgia: 2-Week Lag Prediction",
     sub = paste("Pearson r =", ga_r2),
     xlab = "Wastewater Flu Level (2 Weeks Prior)",
     ylab = "Total Flu Patients Hospitalized",
     pch = 19, col = rgb(0.85, 0.55, 0.13, 0.7), cex = 1.5)
abline(lm(Flu_Total_Hospitalized ~ Wastewater_Lagged, data = ga_lag2), col = "red", lwd = 2)
grid()

dev.off()
cat("Saved: ga_2week_lag.png\n\n")


# ============================================================================
# FINAL SUMMARY
# ============================================================================

print_header("FINAL SUMMARY")

cat("METRIC: Total Patients Hospitalized with Influenza (Regular + ICU beds)\n\n")

cat("1-WEEK LAG RESULTS:\n")
cat("  Mean correlation across states: r =", round(mean(cor_lag1$Pearson_r), 3), "\n")
cat("  Median correlation: r =", round(median(cor_lag1$Pearson_r), 3), "\n")
cat("  States with strong correlation (r > 0.7):", sum(cor_lag1$Pearson_r > 0.7), 
    "of", nrow(cor_lag1), "(", round(100*sum(cor_lag1$Pearson_r > 0.7)/nrow(cor_lag1), 0), "%)\n")
cat("  States with very strong correlation (r > 0.9):", sum(cor_lag1$Pearson_r > 0.9), 
    "of", nrow(cor_lag1), "\n\n")

cat("2-WEEK LAG RESULTS:\n")
cat("  Mean correlation across states: r =", round(mean(cor_lag2$Pearson_r), 3), "\n")
cat("  Median correlation: r =", round(median(cor_lag2$Pearson_r), 3), "\n")
cat("  States with strong correlation (r > 0.7):", sum(cor_lag2$Pearson_r > 0.7), 
    "of", nrow(cor_lag2), "(", round(100*sum(cor_lag2$Pearson_r > 0.7)/nrow(cor_lag2), 0), "%)\n")
cat("  States with very strong correlation (r > 0.9):", sum(cor_lag2$Pearson_r > 0.9), 
    "of", nrow(cor_lag2), "\n\n")

cat("GEORGIA RESULTS:\n")
cat("  1-Week Lag: r =", ga_r1, "\n")
cat("  2-Week Lag: r =", ga_r2, "\n\n")

cat("CONCLUSION:\n")
if (mean(cor_lag1$Pearson_r) > mean(cor_lag2$Pearson_r)) {
  cat("  1-week lag provides stronger prediction than 2-week lag.\n")
} else {
  cat("  2-week lag provides stronger prediction than 1-week lag.\n")
}
cat("  Wastewater surveillance can effectively predict hospitalizations\n")
cat("  1-2 weeks in advance across most U.S. states.\n\n")

# Save tables
write.csv(cor_lag1, "table1_1week_lag_correlations.csv", row.names = FALSE)
write.csv(cor_lag2, "table2_2week_lag_correlations.csv", row.names = FALSE)

cat("Saved: table1_1week_lag_correlations.csv\n")
cat("Saved: table2_2week_lag_correlations.csv\n")

print_header("Complete!")
