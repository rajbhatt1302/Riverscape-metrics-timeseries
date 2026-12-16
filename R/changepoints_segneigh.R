# Change point detection along the Ganga (DGO 0 to 146)
# Algorithm used: Segment Neighbourhood (SegNeigh)
# Cost: Normal likelihood, change in mean (sum of squared deviations)
# Penalty: 10 log(n) per change point, maximum of five segments (Q = 5)
# Minimum segment length: 2 DGOs

library(dplyr)
library(changepoint)

# Read the data and take the median of each metric at every DGO
ganga <- read.csv("data/data_ganga_raw.csv")   # run from the repository folder

dgo_medians <- ganga %>%
  group_by(DGO) %>%
  summarise(ACw = median(ACw, na.rm = TRUE),
            Ww  = median(Ww,  na.rm = TRUE),
            Vw  = median(Vw,  na.rm = TRUE),
            BI  = median(BI,  na.rm = TRUE)) %>%
  arrange(DGO)

metrics <- c("ACw", "Ww", "Vw", "BI")

# Log transform and standardise the four metrics
x <- scale(log(as.matrix(dgo_medians[, metrics])))
n <- nrow(x)

penalty <- 10 * log(n)
Q       <- 5
min_seg <- 2

# SegNeigh: returns the change points (first DGO of each new section)
segneigh <- function(x, Q, min_seg) {

  # Cost of every possible segment from position i to j:
  # sum of squared deviations from the segment mean, summed over the metrics
  cost <- matrix(Inf, n, n)
  for (i in 1:n) {
    for (j in i:n) {
      if (j - i + 1 >= min_seg) {
        seg <- x[i:j, , drop = FALSE]
        cost[i, j] <- sum(sweep(seg, 2, colMeans(seg))^2)
      }
    }
  }

  # best_cost[k, j] = lowest cost of splitting the first j DGOs into k segments
  # last_cp[k, j]   = end of the previous segment in that best split
  best_cost <- matrix(Inf, Q, n)
  last_cp   <- matrix(NA, Q, n)
  best_cost[1, ] <- cost[1, ]

  for (k in 2:Q) {
    for (j in 2:n) {
      for (t in 1:(j - 1)) {
        total <- best_cost[k - 1, t] + cost[t + 1, j]
        if (total < best_cost[k, j]) {
          best_cost[k, j] <- total
          last_cp[k, j]   <- t
        }
      }
    }
  }

  # Number of segments: lowest cost plus the penalty for each change point
  k <- which.min(best_cost[, n] + (0:(Q - 1)) * penalty)

  # Trace back from the last DGO
  cp <- c()
  j <- n
  while (k > 1) {
    j  <- last_cp[k, j]
    cp <- c(j, cp)
    k  <- k - 1
  }
  cp
}

# Joint change points for all four metrics
change_points <- segneigh(x, Q, min_seg)
print(change_points)

# Check each metric against cpt.mean() of the changepoint package
# (printed only; minimum segment length is 1 here, as the package's SegNeigh has none)
for (m in metrics) {
  own <- segneigh(x[, m, drop = FALSE], Q, min_seg = 1)
  pkg <- cpts(suppressWarnings(cpt.mean(x[, m], method = "SegNeigh", Q = Q,
                                        penalty = "Manual", pen.value = penalty)))
  cat(m, "| this code:", own, "| changepoint:", pkg, "\n")
}

# Save changepoints
result <- data.frame(metric = metrics)
for (k in seq_along(change_points)) {
  result[[paste0("change_point_", k, "_DGO")]] <- change_points[k]
}

write.csv(result, "outputs/ganga_change_points_joint.csv", row.names = FALSE)
print(result)

# First DGO of each new section, read by the Python scripts
write.csv(data.frame(first_DGO_of_new_section = change_points),
          "outputs/change_points.csv", row.names = FALSE)
