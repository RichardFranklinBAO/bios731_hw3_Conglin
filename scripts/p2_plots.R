# 1. Plot: Comparison of Iterations and Time
results_long <- results_df %>%
  select(Method, Iterations, Time_Seconds) %>%
  pivot_longer(cols = c(Iterations, Time_Seconds), 
               names_to = "Metric", 
               values_to = "Value")

plot_efficiency <- ggplot(results_long, aes(x = Method, y = Value, fill = Method)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~Metric, scales = "free_y") +
  theme_minimal() +
  labs(title = "Algorithm Efficiency: Iterations vs. Computation Time",
       x = "Optimization Method",
       y = NULL)

# 2. Plot: Forest Plot of Parameter Estimates and 95% CIs
ci_data <- data.frame(
  Method = rep(results_df$Method, 2),
  Parameter = rep(c("Beta 0", "Beta 1"), each = nrow(results_df)),
  Estimate = c(results_df$Beta0_hat, results_df$Beta1_hat),
  Lower = c(ci_newton$lower[1], ci_mm$lower[1], ci_glm_vals[1,1], ci_optim$lower[1],
            ci_newton$lower[2], ci_mm$lower[2], ci_glm_vals[2,1], ci_optim$lower[2]),
  Upper = c(ci_newton$upper[1], ci_mm$upper[1], ci_glm_vals[1,2], ci_optim$upper[1],
            ci_newton$upper[2], ci_mm$upper[2], ci_glm_vals[2,2], ci_optim$upper[2])
)

plot_estimates <- ggplot(ci_data, aes(x = Estimate, y = Method, color = Method)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.2) +
  facet_wrap(~Parameter, scales = "free_x") +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Parameter Estimates and 95% Confidence Intervals",
       x = "Estimate Value",
       y = "Optimization Method")