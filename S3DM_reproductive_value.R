library(pracma)
library(ggplot2)
library(dplyr)
library(ggtext)

# Define constants
alpha <- 0.2 # Speed of predator
lambda <- 0.2 # Speed of prey
mu <- 1 # Mean drift of information with time
x <- 0 # Starting point
time_step <- 0.1 # Time step for numerical integration
time_limit <- 10 # Time limit for numerical integration
k_limit <- 10  # Approximate the sum over the infinite k sum by running between limits of [-10, 10]

# Create initial reserves and t columns
reserves <- c(4:0)
b_t <- c(4:0)
th_d <- rep(NA, 5)
th_h <- rep(NA, 5)
L <- 4
c <- 2

# Create initial dataframe
values <- data.frame(reserves, b_t)
thresholds <- data.frame(reserves, th_d, th_h)

# Integrands

# Integrand for approaching a predator
integrand_ap_pr <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((h - x + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(h - x + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(-mu * (h - x) - ((mu^2) * t / 2)) * sum_k * 0
  return(result)
}
# Integrand for avoiding a predator
integrand_av_pr <- function(t, d, h, below_b_t) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(-mu * (d - x) - ((mu^2) * t / 2)) * sum_k * ((below_b_t * exp(-alpha * t)) + (0 * (1 - exp(-alpha * t))))
  return(result)
}
# Integrand for approaching a prey
integrand_ap_py <- function(t, d, h, below_b_t, above_b_t) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((h - x + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(h - x + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (h - x) - ((mu^2) * t / 2)) * sum_k * ((above_b_t * exp(-lambda * t)) + (below_b_t * (1 - exp(-lambda * t))))
  return(result)
}
# Integrand for avoiding a prey
integrand_av_py <- function(t, d, h, below_b_t) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (d - x) - ((mu^2) * t / 2)) * sum_k * below_b_t
  return(result)
}

# Calculate the expected reward given thresholds d and h
expected_reward <- function(d, h, p, below_b_t, above_b_t) {
  E_ap_pr <- pracma::integral(integrand_ap_pr, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_pr <- pracma::integral(integrand_av_pr, xmin = 0, xmax = time_limit,
                              d = d, h = h, below_b_t = below_b_t, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_ap_py <- pracma::integral(integrand_ap_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, below_b_t = below_b_t, 
                              above_b_t = above_b_t, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_py <- pracma::integral(integrand_av_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, below_b_t = below_b_t, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  
  E_reward <- p * E_ap_pr + p * E_av_pr + (1 - p) * E_ap_py + (1 - p) * E_av_py
  return(E_reward)
}

# Optimize the thresholds d and h to maximize the expected reward
optimize_thresholds <- function(p, below_b_t, above_b_t) {
  d_range <- seq(-0.2, -2, by = -0.2)
  h_range <- seq(0.2, 2, by = 0.2)
  max_reward <- -Inf
  optimal_d <- NA
  optimal_h <- NA
  
  for (d in d_range) {
    for (h in h_range) {
      reward <- expected_reward(d, h, p, below_b_t, above_b_t)
      if (reward > max_reward) {
        max_reward <- reward
        optimal_d <- d
        optimal_h <- h
      }
    }
  }
  
  return(list(optimal_h = optimal_h, optimal_d = optimal_d, max_reward = max_reward))
}

# Function to run the optimization and store results of 100 iterations
run_optimization <- function(p) {
  values <- data.frame(reserves, b_t)
  thresholds <- data.frame(reserves, th_d, th_h)
  
  for (i in 1:100) {
    new_b_t_col_name <- paste0("b_t-", i)
    new_th_d_col_name <- paste0("th_d-", i)
    new_th_h_col_name <- paste0("th_h-", i)
    
    values[[new_b_t_col_name]] <- NA
    thresholds[[new_th_d_col_name]] <- NA
    thresholds[[new_th_h_col_name]] <- NA
    
    prev_b_t_col_name <- if (i == 1) "b_t" else paste0("b_t-", i - 1)
    
    for (j in 1:nrow(values)) {
      if (values$reserves[j] == 0) {
        values[[new_b_t_col_name]][j] <- 0
        thresholds[[new_th_d_col_name]][j] <- NA
        thresholds[[new_th_h_col_name]][j] <- NA
      } else if (values$reserves[j] == L){
        values[[new_b_t_col_name]][j] <- (L - c) + 1
      } else {
        above_b_t <- if (j == 1) values[[prev_b_t_col_name]][j] else values[[prev_b_t_col_name]][j - 1]
        below_b_t <- if (j == nrow(values)) values[[prev_b_t_col_name]][j] else values[[prev_b_t_col_name]][j + 1]
        
        list_thresholds_reward <- optimize_thresholds(p, below_b_t, above_b_t)
        thresholds[[new_th_d_col_name]][j] <- list_thresholds_reward$optimal_d
        thresholds[[new_th_h_col_name]][j] <- list_thresholds_reward$optimal_h
        values[[new_b_t_col_name]][j] <- list_thresholds_reward$max_reward
      }
    }
  }
  
  return(list(values = values, thresholds = thresholds))
}

# Run the optimization for different values of p
p_values <- seq(0.05, 0.95, 0.05)
results_list <- list()

for (p in p_values) {
  results <- run_optimization(p)
  results_list[[paste0("p_", p, "_values")]] <- results$values
  results_list[[paste0("p_", p, "_thresholds")]] <- results$thresholds
}

# Extract the thresholds for reserves = 2 of the 100th iteration
plot_data <- data.frame(p = p_values, th_d = NA, th_h = NA)

for (i in 1:length(p_values)) {
  p <- p_values[i]
  threshold_df <- results_list[[paste0("p_", p, "_thresholds")]]
  plot_data$th_d[i] <- threshold_df[3, "th_d-100"]
  plot_data$th_h[i] <- threshold_df[3, "th_h-100"]
}

# Plot Optimal thresholds vs Probability of predator
p1 <- ggplot(plot_data, aes(x = p)) +
  geom_line(aes(y = th_h, color = "Approach")) +
  geom_line(aes(y = th_d, color = "Avoid")) +
  labs(x = "probability of predator, *p*", y = "optimal thresholds") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-2, 2), breaks = seq(-2, 2, 0.5), expand = c(0, 0)) +
  scale_color_manual(values = c("Avoid" = "blue", "Approach" = "red")) +
  annotate("text", x = 0.4, y = 1, label = "Approach", color = "red") +
  annotate("text", x = 0.4, y = -1.8, label = "Avoid", color = "blue") +
  theme_classic() +
  theme(axis.title.x = ggtext::element_markdown(), legend.position = "none")

# Extract the expected values for reserves = 2 of the 100th iteration
plot_data_5 <- data.frame(p = p_values, exp_re_suc = NA)

for (i in 1:length(p_values)) {
  p <- p_values[i]
  exp_re_suc_df <- results_list[[paste0("p_", p, "_values")]]
  plot_data_5$exp_re_suc[i] <- exp_re_suc_df[3, "b_t-100"]
}

# Plot Expected reproductive success vs Probability of predator
p5 <- ggplot(plot_data_5, aes(x = p, y = exp_re_suc)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(shape = 8, size = 3, color = "black") +
  scale_x_continuous(name = "Probability of predator, *p*", 
                     limits = c(0, 1), 
                     breaks = seq(0, 1, 0.1), 
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Expected reproductive success", 
                     limits = c(0, 3.5),
                     breaks = c(0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5),
                     expand = c(0, 0)) +
  theme_classic() +
  theme(axis.title.x = ggtext::element_markdown(size = 12),
        axis.title.y = element_text(size = 12),
        axis.line.x = element_line(color = "black"),
        axis.line.y = element_line(color = "black"),
        panel.grid = element_blank(),
        axis.ticks = element_line(color = "black"),
        axis.ticks.length = unit(0.2, "cm"),
        legend.position = "none")
