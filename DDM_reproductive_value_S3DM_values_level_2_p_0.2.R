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
integrand_av_pr <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(-mu * (d - x) - ((mu^2) * t / 2)) * sum_k * (1.664047 * exp(-alpha * t))
  return(result)
}
# Integrand for approaching a prey
integrand_ap_py <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((h - x + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(h - x + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (h - x) - ((mu^2) * t / 2)) * sum_k * ((2.577832 * exp(-lambda * t)) + (1.664047 * (1 - exp(-lambda * t))))
  return(result)
}
# Integrand for avoiding a prey
integrand_av_py <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (d - x) - ((mu^2) * t / 2)) * sum_k * 1.664047
  return(result)
}

# Calculate the expected reward given thresholds d and h
expected_reward <- function(d, h, p) {
  E_ap_pr <- pracma::integral(integrand_ap_pr, xmin = 0, xmax = time_limit, 
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_pr <- pracma::integral(integrand_av_pr, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_ap_py <- pracma::integral(integrand_ap_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_py <- pracma::integral(integrand_av_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  
  E_reward <- p * E_ap_pr + p * E_av_pr + (1 - p) * E_ap_py + (1 - p) * E_av_py
  return(E_reward)
}

# Optimize the thresholds d and h to maximize the expected reward
optimize_thresholds <- function(p) {
  d_range <- seq(-0.2, -2, by = -0.2)
  h_range <- seq(0.2, 2, by = 0.2)
  max_reward <- -Inf
  th_d <- NA
  th_h <- NA
  
  for (d in d_range) {
    for (h in h_range) {
      reward <- expected_reward(d, h, p)
      if (reward > max_reward) {
        max_reward <- reward
        th_d <- d
        th_h <- h
      }
    }
  }
  
  return(list(th_h = th_h, th_d = th_d, max_reward = max_reward))
}

# Run the optimization for different values of p
p_values <- seq(0.05, 0.95, 0.05)
results_3 <- data.frame(p = numeric(), th_h = numeric(), th_d = numeric(), max_reward = numeric())

for (p in p_values) {
  res <- optimize_thresholds(p)
  results_3 <- rbind(results_3, data.frame(p = p, th_h = res$th_h, th_d = res$th_d, max_reward = res$max_reward))
}

# Plot Optimal thresholds vs Probability of predator
p3 <- ggplot(results_3, aes(x = p)) +
  geom_line(aes(y = th_h, color = "Approach")) +
  geom_line(aes(y = th_d, color = "Avoid")) +
  scale_x_continuous(name = "Probability of predator, *p*", 
                     limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(name = "Optimal thresholds", 
                     limits = c(-2, 2), breaks = seq(-2, 2, 0.5)) +
  scale_color_manual(values = c("Avoid" = "blue", "Approach" = "red")) +
  theme(legend.position = "none") +
  annotate("text", x = 0.4, y = 1.5, label = "Approach", color = "red") +
  annotate("text", x = 0.4, y = -1.5, label = "Avoid", color = "blue") +
  theme_classic() +
  theme(axis.title.x = ggtext::element_markdown(), legend.position = "none")

# Plot Expected reproductive success vs Probability of predator
p7 <- ggplot(results_3, aes(x = p, y = max_reward)) +
  geom_line(color = "black", linewidth = 1) + 
  geom_point(shape = 10, size = 3, color = "black") + 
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

The following code was used to calculate the DDM values for Figure 3 and Figure 4 in the main text. In this code, the payoffs are replaced with the payoff values of the S3DM for maximizing survival time at a reserve level of 2 and p = 0.2. The code is as follows:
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
integrand_av_pr <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(-mu * (d - x) - ((mu^2) * t / 2)) * sum_k * ((16.31694* exp(-alpha * t)))
  return(result)
}
# Integrand for approaching a prey
integrand_ap_py <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((h - x + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(h - x + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (h - x) - ((mu^2) * t / 2)) * sum_k * ((21.84652 * exp(-lambda * t)) + (16.31694 * (1 - exp(-lambda * t))))
  return(result)
}
# Integrand for avoiding a prey
integrand_av_py <- function(t, d, h) {
  sum_k <- 0
  for (k in -k_limit:k_limit) {
    term <- ((x - d + 2 * k * (h - d)) / (sqrt(2 * pi) * t^(3/2))) * exp(-(x - d + 2 * k * (h - d))^2 / (2 * t))
    sum_k <- sum_k + term
  }
  result <- exp(mu * (d - x) - ((mu^2) * t / 2)) * sum_k * 16.31694
  return(result)
}

# Calculate the expected reward given thresholds d and h
expected_reward <- function(d, h, p) {
  E_ap_pr <- pracma::integral(integrand_ap_pr, xmin = 0, xmax = time_limit, 
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_pr <- pracma::integral(integrand_av_pr, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_ap_py <- pracma::integral(integrand_ap_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  E_av_py <- pracma::integral(integrand_av_py, xmin = 0, xmax = time_limit,
                              d = d, h = h, method = "Kronrod",
                              random = F, no_intervals = time_limit/time_step)
  
  E_reward <- p * E_ap_pr + p * E_av_pr + (1 - p) * E_ap_py + (1 - p) * E_av_py
  return(E_reward)
}

# Optimize the thresholds d and h to maximize the expected reward
optimize_thresholds <- function(p) {
  d_range <- seq(-0.2, -2, by = -0.2)
  h_range <- seq(0.2, 2, by = 0.2)
  max_reward <- -Inf
  th_d <- NA
  th_h <- NA
  
  for (d in d_range) {
    for (h in h_range) {
      reward <- expected_reward(d, h, p)
      if (reward > max_reward) {
        max_reward <- reward
        th_d <- d
        th_h <- h
      }
    }
  }
  
  return(list(th_h = th_h, th_d = th_d, max_reward = max_reward))
}

# Run the optimization for different values of p
p_values <- seq(0.05, 0.95, 0.05)
results_4 <- data.frame(p = numeric(), th_h = numeric(), th_d = numeric(), max_reward = numeric())

for (p in p_values) {
  res <- optimize_thresholds(p)
  results_4 <- rbind(results_4, data.frame(p = p, th_h = res$th_h, th_d = res$th_d, max_reward = res$max_reward))
}

# Plot Optimal thresholds vs Probability of predator
p4 <- ggplot(results_4, aes(x = p)) +
  geom_line(aes(y = th_h, color = "Approach")) +
  geom_line(aes(y = th_d, color = "Avoid")) +
  scale_x_continuous(name = "Probability of predator, *p*", 
                     limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(name = "Optimal thresholds", 
                     limits = c(-2, 2), breaks = seq(-2, 2, 0.5)) +
  scale_color_manual(values = c("Avoid" = "blue", "Approach" = "red")) +
  theme(legend.position = "none") +
  annotate("text", x = 0.4, y = 1.8, label = "Approach", color = "red") +
  annotate("text", x = 0.4, y = -1.1, label = "Avoid", color = "blue") +
  theme_classic() +
  theme(axis.title.x = ggtext::element_markdown(), legend.position = "none")

# Plot Expected survival time vs Probability of predator
p8 <- ggplot(results_4, aes(x = p, y = max_reward)) +
  geom_line(color = "black", linewidth = 1) + 
  geom_point(shape = 5, size = 3, color = "black") +
  scale_x_continuous(name = "Probability of predator, *p*", 
                     limits = c(0, 1), 
                     breaks = seq(0, 1, 0.1), 
                     expand = c(0, 0)) +  
  scale_y_continuous(name = "Expected survival time", 
                     limits = c(0, 65),  
                     breaks = seq(0, 65, by = 5), 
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
