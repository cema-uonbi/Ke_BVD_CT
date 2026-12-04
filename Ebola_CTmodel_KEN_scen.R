## =============================================================================
## Ebola model capturing IPC, health staff infections and quarantine. 

library(ggplot2); library(dplyr); library(tidyr); library(openxlsx)
set.seed(2026)

t_end <- as.integer(Sys.getenv("TEND", "30")); n_sim <- as.integer(Sys.getenv("NSIM", "2000")); dt <- 0.1
out_dir <- "scenario_outputs"; dir.create(out_dir, showWarnings = FALSE)

## ---- Parameters
params <- list(
  mu = 1 / (68 * 365),# life expectancy
  beta_I = 0.2, #Infections caused per day by one ill person in the community
  beta_Hp = 0.13,# Infections caused per day by one patient in partial isolation. It only counts when hp_community = TRUE.
  beta_D = 0.3006, #Infections caused per day by one infectious dead body, mostly at funerals
  p_close = 0.70, #Share of all infections that happen between close contacts. 
  sigma = 1 / 9.4,# incubation rate
  inc_mean = 9.4,
  inc_sd = 7.4,# Gamma incubation rate
  eta = 1 / 1,# Rate at which a contact who falls ill in quarantine is moved to full isolation (within about 1 day)
  h = 1 / 5,# Rate at which an ill person in the community is admitted (about 5 days after onset)
  phi_max = 0.80, #The highest share of admissions that go to full isolation, which stands for ward IPC
  alpha = 0.05, #How fast full isolation scales up. It reaches half of phi_max at about day 14.
  K = 50,#Number of full isolation beds. Once Hf passes 50, community cases are sent to partial isolation instead.
  nu_I = 1 / 10,# Rate of recovery
  cfr_I = 0.70, # rate of death
  nu_H = 1 / 10,
  cfr_H = 0.50,
  b = 1 / 2, # rate of burial, about 2 days after death
  theta = 0.50, # Share of burials that are safe (safe burial effectiveness)
  xi = 1 / 7, # Rate at which an infectious body loses the virus if it is not safely buried
  zeta = 1 / 7, #The same for a safely buried body. It is only used for counting and does not affect spread.
  ## HCW pathway (ASSUMPTIONS, illustrative)
  N_h      = 400,   # HCWs caring for Ebola patients (isolation + referral facilities)
  beta_hcw = 0.15,  # HCW infections per patient in partial isolation per day with no IPC
  ipc_hcw  = 0.95,  # HCW IPC effectiveness (good IPC)
  ## Does a patient in partial isolation (Hp) also infect the community?
  ## The schematic draws Hp as infectious (red) but its dashed line only reaches
  ## the health workers. TRUE keeps the previous behaviour (beta_Hp in lambda).
  hp_community = as.logical(Sys.getenv("HP_COMMUNITY", "TRUE")) #Switch for whether Hp patients add to community infection
)

phi_t <- function(phi_max, alpha, t) phi_max * (1 - exp(-alpha * t))
g_cap <- function(Hf, K) 1 / (1 + exp(Hf - K))
p_reach <- function(T, p) {
  shape <- (p$inc_mean / p$inc_sd)^2; rate <- p$inc_mean / p$inc_sd^2
  pgamma(T, shape = shape, rate = rate, lower.tail = FALSE)
}

## Basic reproduction number for one untraced case, by route (no tracing).
## phi is the share admitted to full isolation (0 at declaration, phi_max later).
R0_parts <- function(p, phi) {
  bHp <- if (isTRUE(p$hp_community)) p$beta_Hp else 0
  outI <- p$h + p$nu_I + p$mu                              # rate of leaving I
  pHp  <- (1 - phi) * p$h / outI                           # I -> Hp
  pDi  <- p$cfr_I * p$nu_I / outI + pHp * p$cfr_H * p$nu_H / (p$nu_H + p$mu)
  c(I  = p$beta_I / outI,
    Hp = pHp * bHp / (p$nu_H + p$mu),
    Di = pDi * p$beta_D / (p$theta * p$b + p$xi))
}
r0_start <- sum(R0_parts(params, 0)); r0_late <- sum(R0_parts(params, params$phi_max))
cat(sprintf("R0 without tracing: %.2f at declaration, %.2f once full isolation reaches phi_max\n",
            r0_start, r0_late))
print(round(R0_parts(params, 0), 2))

## ---- Scenario definitions ---------------------------------------------------
scen <- data.frame(
  label        = c("IPC (100%)",
                   "IPC (75%)",
                   "IPC (50%)",
                   "IPC (25%)"),
  short        = c("Likely", "Moderate", "Worst case", "Worstest case"),
  cov_close    = c(0.90, 0.90, 0.90, 0.90),#Share of close and of other contacts who are listed
  cov_casual   = c(0.90, 0.90, 0.90, 0.90),
  delay_close  = c(1, 1, 1, 1),#Days from a case’s detection to reaching that case’s contacts
  delay_casual = c(2, 2, 2, 2),
  phi_max      = c(1.0, 0.75, 0.50, 0.25),   # ward IPC (share of admissions fully isolated)
  ipc_hcw      = c(1.0, 0.75, 0.50,0.25),   # HCW protection
  I0           = c(1, 4, 4, 4),            # infectious community cases at declaration
  Eu0          = c(5, 5, 5, 5),          # untraced exposed at declaration
  stringsAsFactors = FALSE)

#rho_c= Share of all infections that are close contacts reached before they fall ill. It equals p_close × cov_close × P(incubation > delay)
#rho_o= The same for other contacts, using 0.30 and cov_casual
#1-rho_c-rho_o= Infections that are never traced, or are reached after they fall ill
set_scen <- function(p, s) {
  p$rho_c <- p$p_close * s$cov_close * p_reach(s$delay_close, p)
  p$rho_o <- (1 - p$p_close) * s$cov_casual * p_reach(s$delay_casual, p)
  p$phi_max <- s$phi_max; p$ipc_hcw <- s$ipc_hcw
  p
}

exits <- function(X, rates, dt) {
  n <- length(X)
  if (is.null(dim(rates))) rates <- matrix(rates, n, length(rates), byrow = TRUE)
  k <- ncol(rates); tot <- rowSums(rates)
  out <- matrix(0L, n, k); rem <- rbinom(n, X, 1 - exp(-tot * dt)); left <- tot
  for (j in seq_len(k - 1)) {
    pj <- ifelse(left > 0, rates[, j] / left, 0)
    out[, j] <- rbinom(n, rem, pmin(pmax(pj, 0), 1))
    rem <- rem - out[, j]; left <- left - rates[, j]
  }
  out[, k] <- rem; out
}

## ---- Simulation: returns daily counts (n_sim x t_end) ----------------------
## Compartments follow the schematic. Eu0 from earlier versions is now just the
## starting value of Eu, and the separate Ih box is gone: an infected health
## worker who falls ill moves from Eh straight into I.
simulate <- function(p, I0, Eu0, n_sim, t_end, dt) {
  N0 <- 1e6
  z <- function(v) rep(as.integer(v), n_sim)
  st <- list(S = z(N0 - I0 - Eu0), Ec = z(0), Eo = z(0), Eu = z(Eu0),
             Iq = z(0), I = z(I0), Hf = z(0), Hp = z(0), Di = z(0), Pb = z(0),
             Dn = z(0), R = z(0), Sh = z(p$N_h), Eh = z(0))
  dI <- p$cfr_I * p$nu_I; gI <- (1 - p$cfr_I) * p$nu_I
  dH <- p$cfr_H * p$nu_H; gH <- (1 - p$cfr_H) * p$nu_H
  bHp <- if (isTRUE(p$hp_community)) p$beta_Hp else 0
  spd <- round(1 / dt)
  mk <- function() matrix(0L, n_sim, t_end)
  inf_d <- mk(); case_q <- mk(); case_c <- mk(); case_h <- mk(); death_d <- mk()
  for (s in seq_len(round(t_end / dt))) {
    t <- (s - 1) * dt; d <- (s - 1) %/% spd + 1
    N <- st$S + st$Ec + st$Eo + st$Eu + st$Iq + st$I + st$Hf + st$Hp +
      st$R + st$Sh + st$Eh
    lambda   <- (p$beta_I * st$I + bHp * st$Hp + p$beta_D * st$Di) / N
    lambda_h <- p$beta_hcw * (1 - p$ipc_hcw) * st$Hp / p$N_h
    phi_full <- phi_t(p$phi_max, p$alpha, t) * g_cap(st$Hf, p$K)
    
    ## S: infection (split into traced close, traced other, untraced) or background death
    eS  <- exits(st$S, cbind(lambda, p$mu), dt); inf <- eS[, 1]
    new_c <- rbinom(n_sim, inf, p$rho_c)
    new_o <- rbinom(n_sim, inf - new_c, ifelse(p$rho_c < 1, p$rho_o / (1 - p$rho_c), 0))
    new_u <- inf - new_c - new_o
    eSh <- exits(st$Sh, lambda_h, dt)
    
    eEc <- exits(st$Ec, c(p$sigma, p$mu), dt)
    eEo <- exits(st$Eo, c(p$sigma, p$mu), dt)
    eEu <- exits(st$Eu, c(p$sigma, p$mu), dt)
    eEh <- exits(st$Eh, p$sigma, dt)
    eIq <- exits(st$Iq, c(p$eta, p$mu), dt)
    eI  <- exits(st$I,  cbind(phi_full * p$h, (1 - phi_full) * p$h, dI, gI, p$mu), dt)
    eHf <- exits(st$Hf, c(dH, gH, p$mu), dt)
    eHp <- exits(st$Hp, c(dH, gH, p$mu), dt)
    eDi <- exits(st$Di, c(p$theta * p$b, p$xi), dt)
    ePb <- exits(st$Pb, p$zeta, dt)
    eR  <- exits(st$R,  p$mu, dt)
    births <- rpois(n_sim, p$mu * N0 * dt)
    
    st$S  <- st$S + births - inf - eS[, 2]
    st$Ec <- st$Ec + new_c - rowSums(eEc)
    st$Eo <- st$Eo + new_o - rowSums(eEo)
    st$Eu <- st$Eu + new_u - rowSums(eEu)
    st$Sh <- st$Sh - eSh[, 1]
    st$Eh <- st$Eh + eSh[, 1] - eEh[, 1]
    st$Iq <- st$Iq + eEc[, 1] + eEo[, 1] - rowSums(eIq)
    st$I  <- st$I + eEu[, 1] + eEh[, 1] - rowSums(eI)
    st$Hf <- st$Hf + eIq[, 1] + eI[, 1] - rowSums(eHf)
    st$Hp <- st$Hp + eI[, 2] - rowSums(eHp)
    st$Di <- st$Di + eI[, 3] + eHp[, 1] - rowSums(eDi)
    st$Pb <- st$Pb + eHf[, 1] + eDi[, 1] - rowSums(ePb)
    st$Dn <- st$Dn + eDi[, 2] + ePb[, 1]
    st$R  <- st$R + eI[, 4] + eHf[, 2] + eHp[, 2] - eR[, 1]
    
    inf_d[, d]   <- inf_d[, d] + inf + eSh[, 1]
    case_q[, d]  <- case_q[, d] + eEc[, 1] + eEo[, 1]   # onset while in quarantine
    case_c[, d]  <- case_c[, d] + eEu[, 1]              # onset in the community
    case_h[, d]  <- case_h[, d] + eEh[, 1]              # onset in an infected HCW
    death_d[, d] <- death_d[, d] + eI[, 3] + eHf[, 1] + eHp[, 1]
  }
  list(inf = inf_d, case_q = case_q, case_c = case_c, case_h = case_h,
       cases = case_q + case_c + case_h, deaths = death_d)
}

## ---- Run --------------------------------------------------------------------
q <- function(m, pr) apply(m, 2, quantile, pr)
res <- lapply(seq_len(nrow(scen)), function(i) {
  s <- scen[i, ]
  sim <- simulate(set_scen(params, s), s$I0, s$Eu0, n_sim, t_end, dt)
  cum_inf <- t(apply(sim$inf, 1, cumsum)); cum_cas <- t(apply(sim$cases, 1, cumsum))
  cum_dth <- t(apply(sim$deaths, 1, cumsum))
  list(daily = data.frame(
    scenario = s$short, day = 1:t_end,
    inf_med = q(sim$inf, .5), inf_lo = q(sim$inf, .025), inf_hi = q(sim$inf, .975),
    inf_mean = colMeans(sim$inf),
    cuminf_med = q(cum_inf, .5), cuminf_lo = q(cum_inf, .025), cuminf_hi = q(cum_inf, .975),
    case_med = q(sim$cases, .5), case_lo = q(sim$cases, .025), case_hi = q(sim$cases, .975),
    case_mean = colMeans(sim$cases),
    q_mean = colMeans(sim$case_q), c_mean = colMeans(sim$case_c), h_mean = colMeans(sim$case_h),
    cumcase_med = q(cum_cas, .5), cumcase_lo = q(cum_cas, .025), cumcase_hi = q(cum_cas, .975),
    death_mean = colMeans(sim$deaths), cumdeath_med = q(cum_dth, .5)),
    tot = data.frame(scenario = s$short,
                     infections = rowSums(sim$inf), cases = rowSums(sim$cases),
                     community = rowSums(sim$case_c), hcw = rowSums(sim$case_h),
                     quarantine = rowSums(sim$case_q), deaths = rowSums(sim$deaths),
                     active_d90 = rowSums(sim$inf[, (t_end - 13):t_end]) > 0))
})
daily <- bind_rows(lapply(res, `[[`, "daily"))
tot   <- bind_rows(lapply(res, `[[`, "tot"))
daily$scenario <- factor(daily$scenario, scen$short)

summ <- tot %>% group_by(scenario) %>% summarise(
  infections_median = median(infections), infections_lo = quantile(infections, .025),
  infections_hi = quantile(infections, .975),
  cases_median = median(cases), cases_lo = quantile(cases, .025), cases_hi = quantile(cases, .975),
  cases_mean = mean(cases),
  pct_onset_in_quarantine = 100 * sum(quarantine) / sum(cases),
  pct_community = 100 * sum(community) / sum(cases),
  pct_hcw = 100 * sum(hcw) / sum(cases),
  hcw_cases_mean = mean(hcw),
  deaths_median = median(deaths),
  pct_runs_still_transmitting_day90 = 100 * mean(active_d90), .groups = "drop") %>%
  mutate(scenario = factor(scenario, scen$short)) %>% arrange(scenario)
print(as.data.frame(summ), digits = 3)

## ---- Line graph: daily new infections --------------------------------------
cols <- c("Likely" = "#009E73", "Moderate" = "#E69F00", "Worst case" = "#D55E00")
lab_map <- setNames(c("Infection Prevention Control (100%)",
                      "Infection Prevention Control (75%)",
                      "Infection Prevention Control (50%)",
                      "Infection Prevention Control (25%)"),
                    scen$short)
g <- ggplot(daily, aes(day, inf_mean, colour = scenario)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = cols, labels = lab_map) +
  scale_x_continuous(breaks = seq(0, 90, 10), expand = expansion(mult = c(0, .02))) +
  scale_y_continuous(expand = expansion(mult = c(0, .05))) +
  labs(
    x = "Days since declaration", y = "New infections per day", colour = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  theme_bw(base_size = 16) +
  theme(legend.position = "bottom", text = element_text(colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold"),
        panel.grid.major.y = element_line(colour = "#E6E6E6", linewidth = .3))
ggsave(file.path(out_dir, "daily_infections_3_scenarios.png"), g, width = 11, height = 7, dpi = 300, bg = "white")

g2 <- ggplot(daily, aes(day, cuminf_med, colour = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = cuminf_lo, ymax = cuminf_hi), alpha = .15, colour = NA) +
  geom_line(linewidth = 1.1) + 
  #geom_vline(aes(xintercept = 16), linetype=2)+
 # geom_hline(aes(yintercept = 6), linetype=2)+
 # annotate(geom ="pointrange" ,x=16, y=8, xmin=16, ymin=9, xmax = 18, ymax=20)+
  #annotate(geom ="text" ,x=20, y=105, label="Kenya current situation")+
  #annotate(geom="segment", ,x=16, y=12, xend = 20, yend=100)+
  scale_colour_manual(values = cols, labels = lab_map) + scale_fill_manual(values = cols, labels = lab_map) +
  scale_x_continuous(breaks = seq(0, 90, 10), expand = expansion(mult = c(0, .02))) +
  labs(#title = "Projected cumulative Ebola infections over three months, by scenario",
    #subtitle = "Line is the median and the shaded band holds 95% of simulations.",
    x = "Days since declaration", y = "Cumulative infections", colour = NULL, fill = NULL) +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
  theme_bw(base_size = 16) +
  theme(legend.position = "bottom", text = element_text(colour = "black"),
        axis.text = element_text(colour = "black"), plot.title = element_text(face = "bold"))
ggsave(file.path(out_dir, "cumulative_infections_3_scenarios.png"), g2, width = 11, height = 7, dpi = 300, bg = "white")

## ---- Excel ------------------------------------------------------------------
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", wrapText = TRUE, valign = "top",
                  border = "bottom")
r1 <- function(x) round(x, 1)

## Sheet 1: daily new cases, scenarios side by side (means)
wide <- daily %>% select(scenario, day, case_mean) %>%
  pivot_wider(names_from = scenario, values_from = case_mean)
wide2 <- daily %>% select(scenario, day, inf_mean) %>%
  pivot_wider(names_from = scenario, values_from = inf_mean)
side <- data.frame(Day = wide$day,
                   `Likely new cases` = r1(wide$Likely), `Moderate new cases` = r1(wide$Moderate),
                   `Worst case new cases` = r1(wide$`Worst case`),
                   `Likely new infections` = r1(wide2$Likely), `Moderate new infections` = r1(wide2$Moderate),
                   `Worst case new infections` = r1(wide2$`Worst case`), check.names = FALSE)
addWorksheet(wb, "All scenarios daily")
writeData(wb, "All scenarios daily",
          "Average number of new cases (symptom onset) and new infections per day. Day 1 is the first day after declaration.",
          startRow = 1)
writeData(wb, "All scenarios daily", side, startRow = 3, headerStyle = hs)
setColWidths(wb, "All scenarios daily", 1:7, c(8, rep(16, 6)))
freezePane(wb, "All scenarios daily", firstActiveRow = 4)

for (sc in scen$short) {
  d <- daily %>% filter(scenario == sc)
  tab <- data.frame(
    Day = d$day,
    `New cases (average)` = r1(d$case_mean),
    `New cases (median)` = d$case_med, `New cases lower 95%` = d$case_lo, `New cases upper 95%` = d$case_hi,
    `Onset in quarantine (average)` = r1(d$q_mean), `Onset in community (average)` = r1(d$c_mean),
    `Onset in health workers (average)` = r1(d$h_mean),
    `Cumulative cases (median)` = d$cumcase_med, `Cumulative cases lower 95%` = d$cumcase_lo,
    `Cumulative cases upper 95%` = d$cumcase_hi,
    `New infections (average)` = r1(d$inf_mean),
    `Cumulative infections (median)` = d$cuminf_med,
    `Deaths (average)` = r1(d$death_mean), `Cumulative deaths (median)` = d$cumdeath_med,
    check.names = FALSE)
  addWorksheet(wb, sc)
  writeData(wb, sc, lab_map[[sc]], startRow = 1)
  writeData(wb, sc, tab, startRow = 3, headerStyle = hs)
  setColWidths(wb, sc, 1:ncol(tab), c(7, rep(14, ncol(tab) - 1)))
  freezePane(wb, sc, firstActiveRow = 4)
}

s_out <- summ %>% transmute(Scenario = as.character(scenario),
                            `Infections in 90 days (median)` = round(infections_median),
                            `Infections 95% range` = sprintf("%d to %d", round(infections_lo), round(infections_hi)),
                            `Cases in 90 days (median)` = round(cases_median),
                            `Cases 95% range` = sprintf("%d to %d", round(cases_lo), round(cases_hi)),
                            `Cases in 90 days (average)` = round(cases_mean),
                            `% of cases detected while in quarantine` = round(pct_onset_in_quarantine),
                            `% of cases with onset in the community` = round(pct_community),
                            `% of cases in health workers` = round(pct_hcw, 1),
                            `Deaths in 90 days (median)` = round(deaths_median),
                            `% of simulations still transmitting in the last 2 weeks` = round(pct_runs_still_transmitting_day90))
names(s_out) <- sub("90 days", paste(t_end, "days"), names(s_out))   # label by actual run length
sum_sheet <- paste("Summary", t_end, "days")
addWorksheet(wb, sum_sheet)
writeData(wb, sum_sheet, s_out, headerStyle = hs)
setColWidths(wb, sum_sheet, 1:ncol(s_out), c(14, rep(18, ncol(s_out) - 1)))

