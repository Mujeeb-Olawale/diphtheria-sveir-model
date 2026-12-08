# Diphtheria Transmission Dynamics and the Impact of Vaccination
# Reconstructed R implementation based on the 2024 undergraduate dissertation.
# This is a reconstruction, NOT the recovered original 2024 source file.

# Required packages
required_packages <- c("deSolve", "ggplot2", "reshape2")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(deSolve)
library(ggplot2)
library(reshape2)

# ------------------------------------------------------------
# 1. Model parameters
# ------------------------------------------------------------

parameters <- c(
  Lambda = 0.42,       # Recruitment rate (individuals/day)
  beta   = 0.75,       # Transmission rate
  rho    = 0.002,      # Waning vaccination rate
  epsilon = 0.01,      # Vaccination rate
  sigma  = 0.30,       # Progression rate: exposed -> infectious
  delta  = 0.015,      # Disease-induced mortality rate
  theta  = 0.12,       # Recovery rate
  tau    = 0.85,       # Vaccine efficacy
  mu     = 0.000042    # Natural mortality rate
)

# Initial population: total = 10,000
initial_state <- c(
  S = 6650,
  V = 3000,
  E = 200,
  I = 100,
  R = 50
)

# Simulation period: 0 to 100 days
times <- seq(0, 100, by = 1)

# ------------------------------------------------------------
# 2. SVEIR model
# ------------------------------------------------------------

sveir_model <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {

    N <- S + V + E + I + R
    force_of_infection <- beta * I / N

    dS <- Lambda -
      force_of_infection * S -
      mu * S -
      epsilon * S +
      rho * V

    dV <- epsilon * S -
      rho * V -
      (1 - tau) * force_of_infection * V -
      mu * V

    dE <- force_of_infection * S +
      (1 - tau) * force_of_infection * V -
      (mu + sigma) * E

    dI <- sigma * E -
      (mu + delta + theta) * I

    dR <- theta * I - mu * R

    list(c(dS, dV, dE, dI, dR))
  })
}

# ------------------------------------------------------------
# 3. Run the baseline simulation
# ------------------------------------------------------------

baseline_output <- as.data.frame(
  ode(
    y = initial_state,
    times = times,
    func = sveir_model,
    parms = parameters
  )
)

# Save numerical output
write.csv(
  baseline_output,
  "baseline_simulation_results.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Plot the five population compartments
# ------------------------------------------------------------

baseline_long <- melt(
  baseline_output,
  id.vars = "time",
  variable.name = "Compartment",
  value.name = "Population"
)

compartment_plot <- ggplot(
  baseline_long,
  aes(x = time, y = Population, colour = Compartment)
) +
  geom_line(linewidth = 0.9) +
  labs(
    title = "Diphtheria transmission dynamics",
    x = "Time (days)",
    y = "Number of individuals",
    colour = "Compartment"
  ) +
  theme_minimal()

ggsave(
  "population_dynamics.png",
  plot = compartment_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 5. Explore different vaccination rates
# ------------------------------------------------------------

vaccination_rates <- c(0.01, 0.05, 0.10, 0.15, 0.20)

vaccination_results <- lapply(vaccination_rates, function(rate) {
  scenario_parameters <- parameters
  scenario_parameters["epsilon"] <- rate

  result <- as.data.frame(
    ode(
      y = initial_state,
      times = times,
      func = sveir_model,
      parms = scenario_parameters
    )
  )

  result$vaccination_rate <- factor(
    rate,
    levels = vaccination_rates
  )

  result
})

vaccination_output <- do.call(rbind, vaccination_results)

# Save scenario outputs
write.csv(
  vaccination_output,
  "vaccination_scenario_results.csv",
  row.names = FALSE
)

# Infectious population under different vaccination rates
infectious_plot <- ggplot(
  vaccination_output,
  aes(
    x = time,
    y = I,
    colour = vaccination_rate
  )
) +
  geom_line(linewidth = 0.9) +
  labs(
    title = "Effect of vaccination rate on infectious population",
    x = "Time (days)",
    y = "Number of infectious individuals",
    colour = "Vaccination rate"
  ) +
  theme_minimal()

ggsave(
  "vaccination_effect_infectious.png",
  plot = infectious_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# Susceptible population under different vaccination rates
susceptible_plot <- ggplot(
  vaccination_output,
  aes(
    x = time,
    y = S,
    colour = vaccination_rate
  )
) +
  geom_line(linewidth = 0.9) +
  labs(
    title = "Effect of vaccination rate on susceptible population",
    x = "Time (days)",
    y = "Number of susceptible individuals",
    colour = "Vaccination rate"
  ) +
  theme_minimal()

ggsave(
  "vaccination_effect_susceptible.png",
  plot = susceptible_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 6. Basic numerical checks
# ------------------------------------------------------------

cat("Initial population:", sum(initial_state), "\n")
cat("Baseline final population:",
    sum(baseline_output[nrow(baseline_output), c("S", "V", "E", "I", "R")]),
    "\n")
cat("Baseline peak infectious population:",
    max(baseline_output$I), "\n")
cat("Day of peak infectious population:",
    baseline_output$time[which.max(baseline_output$I)], "\n")

# End of reconstructed simulation script
