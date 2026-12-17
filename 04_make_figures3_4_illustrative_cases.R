# Figures 3 and 4: two prespecified illustrative cases selected via a private mapping.
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")

a <- load_analysis()
case_selection <- read_private(
  "case_selection.csv", c("case_label", "ptid"),
  cols(case_label = col_integer(), ptid = col_double())
)
stopifnot(nrow(case_selection) == 2L,
          setequal(case_selection$case_label, c(1L, 2L)),
          !anyDuplicated(case_selection$ptid),
          all(case_selection$ptid %in% a$cohort$ptid))
case_id <- function(label) case_selection$ptid[match(label, case_selection$case_label)]

# -------------------------------------------------------------------------
# Figure 3, version 2
# Rebuild the illustrative-case figure using the visual logic of the
# historical dka_ms1_figure3.R script, but exclusively with current,
# validated analysis objects.
# -------------------------------------------------------------------------

mytheme <- theme_classic() +
  theme(
    axis.title.y = element_text(size = 14, margin = margin(r = 8)),
    axis.text.y  = element_text(size = 12, colour = "black"),
    axis.title.x = element_text(size = 14, margin = margin(t = 6)),
    axis.text.x  = element_text(size = 12, colour = "black"),
    plot.title   = element_text(size = 16, face = "bold", hjust = 0),
    legend.title = element_blank(),
    legend.text  = element_text(size = 11),
    axis.title.y.right = element_text(angle = 90, margin = margin(l = 8)),
    axis.line = element_line(colour = "black", linewidth = 0.5),
    axis.ticks = element_line(colour = "black", linewidth = 0.4),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    plot.margin = margin(7, 9, 7, 9)
  )

presentation_source <- read_source("presentation")

presentation_labs <- a$presentation %>%
  transmute(
    ptid,
    source_id,
    manuscript_id,
    source_row = match(ptid, presentation_source$ptid) + 1L,
    Gluc = .data[["P-glucose (mmol/l)"]],
    Na   = .data[["P-sodium (mmol/l)"]],
    Osm  = .data[["P-osmolality (mosm/l)"]],
    ph   = .data[["P-pH"]],
    hco3 = .data[["P-bicarbonate (mmol/l)"]]
  ) %>%
  pivot_longer(
    cols = c(Gluc, Na, Osm, ph, hco3),
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(
    TIME_h = 0,
    observation_source = "presentation",
    source_file = files["presentation"]
  )

make_case_labs <- function(pid, duration_h) {

  baseline <- presentation_labs %>%
    filter(ptid == pid)

  availability <- baseline %>%
    transmute(
      variable,
      presentation_value_available = !is.na(value)
    )

  serial <- a$labs %>%
    filter(
      ptid == pid,
      within_protocol_episode,
      TIME_h >= 0,
      TIME_h <= duration_h
    ) %>%
    pivot_longer(
      cols = c(Gluc, Na, Osm, ph, hco3),
      names_to = "variable",
      values_to = "value"
    ) %>%
    left_join(availability, by = "variable") %>%
    filter(!(presentation_value_available & abs(TIME_h) <= 1/60)) %>%
    transmute(
      ptid,
      source_id,
      manuscript_id,
      source_row,
      variable,
      value,
      TIME_h,
      observation_source = "serial_lab",
      source_file = files["labs"]
    )

  bind_rows(baseline, serial) %>%
    arrange(variable, TIME_h, observation_source, source_row)
}

labs_to_wide <- function(lab_long) {
  lab_long %>%
    select(TIME_h, variable, value) %>%
    distinct(TIME_h, variable, .keep_all = TRUE) %>%
    pivot_wider(
      names_from = variable,
      values_from = value,
      values_fn = dplyr::first
    ) %>%
    arrange(TIME_h)
}

get_x_breaks <- function(xmax) {
  seq(0, ceiling(xmax / 4) * 4, by = 4)
}

make_case_plots <- function(pid, case_label) {

  duration_h <- a$episodes$treatment_duration_h[a$episodes$ptid == pid]
  stopifnot(length(duration_h) == 1, is.finite(duration_h))

  events_case <- a$events %>%
    filter(
      ptid == pid,
      !is.na(rate_mLh),
      TIME_h >= -0.05,
      TIME_h <= duration_h
    ) %>%
    arrange(infusion_type, TIME_h, source_row)

  bes <- events_case %>% filter(infusion_type == "BES")
  g50 <- events_case %>% filter(infusion_type == "G50")
  nacl3 <- events_case %>% filter(infusion_type == "NaCl3")

  lab_long <- make_case_labs(pid, duration_h)
  lab_wide <- labs_to_wide(lab_long)

  # Case 2 has a protocol episode longer than the previous 20-hour display
  # window. Extend only the Figure 4 case to the next four-hour boundary so no
  # documented within-episode event or laboratory observation is clipped.
  xmax <- if(case_label == 2) ceiling(duration_h / 4) * 4 else 21
  xbreaks <- seq(0, xmax, by = 4)

  p1 <- ggplot() +
    geom_step(
      data = g50,
      aes(x = TIME_h, y = rate_mLh * 7.5),
      colour = "#0072B2",
      linewidth = 0.9,
      direction = "hv",
      na.rm = TRUE
    ) +
    geom_step(
      data = bes,
      aes(x = TIME_h, y = rate_mLh),
      colour = "black",
      linewidth = 0.9,
      direction = "hv",
      na.rm = TRUE
    ) +
    geom_step(
      data = nacl3,
      aes(x = TIME_h, y = rate_mLh * 7.5),
      colour = "#E69F00",
      linewidth = 0.9,
      direction = "hv",
      na.rm = TRUE
    ) +
    scale_x_continuous(
      name = "Time from first BES event (h)",
      limits = c(0, xmax),
      breaks = xbreaks,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      name = "BES infusion rate (mL/h)",
      breaks = seq(0, 600, by = 100),
      sec.axis = sec_axis(
        ~ . / 7.5,
        name = "G50 and 3% NaCl infusion rates (mL/h)",
        breaks = seq(0, 80, by = 10)
      )
    ) +
    labs(title = paste0("Case ", case_label, ": infusion rates")) +
    mytheme

  acid_hco3_range <- range(c(0, lab_wide$hco3), na.rm = TRUE)
  acid_ph_range <- range(lab_wide$ph, na.rm = TRUE)
  stopifnot(
    all(is.finite(acid_hco3_range)),
    all(is.finite(acid_ph_range)),
    diff(acid_hco3_range) > 0,
    diff(acid_ph_range) > 0
  )
  acid_ph_scale <- diff(acid_hco3_range) / diff(acid_ph_range)
  acid_ph_offset <- acid_hco3_range[1] - acid_ph_range[1] * acid_ph_scale
  ph_to_hco3_axis <- function(x) x * acid_ph_scale + acid_ph_offset
  hco3_axis_to_ph <- function(x) (x - acid_ph_offset) / acid_ph_scale

  p2 <- ggplot(lab_wide, aes(x = TIME_h)) +
    geom_line(aes(y = hco3), colour = "#0072B2", linewidth = 0.9, na.rm = TRUE) +
    geom_point(aes(y = hco3), colour = "#0072B2", size = 1.8, na.rm = TRUE) +
    geom_line(aes(y = ph_to_hco3_axis(ph)), colour = "black", linewidth = 0.9, na.rm = TRUE) +
    geom_point(aes(y = ph_to_hco3_axis(ph)), colour = "black", size = 1.8, na.rm = TRUE) +
    scale_x_continuous(
      name = "Time from first BES event (h)",
      limits = c(0, xmax),
      breaks = xbreaks,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      name = "HCO3 (mmol/L)",
      breaks = pretty(acid_hco3_range),
      sec.axis = sec_axis(
        ~ hco3_axis_to_ph(.),
        name = "pH",
        breaks = pretty(acid_ph_range)
      )
    ) +
    labs(title = "Acid-base recovery") +
    mytheme

  p3 <- ggplot(lab_wide, aes(x = TIME_h)) +
    geom_line(aes(y = Na), colour = "#0072B2", linewidth = 0.9, na.rm = TRUE) +
    geom_point(aes(y = Na), colour = "#0072B2", size = 1.8, na.rm = TRUE) +
    geom_line(aes(y = Gluc + 120), colour = "#D55E00", linewidth = 0.9, na.rm = TRUE) +
    geom_point(aes(y = Gluc + 120), colour = "#D55E00", size = 1.8, na.rm = TRUE) +
    scale_x_continuous(
      name = "Time from first BES event (h)",
      limits = c(0, xmax),
      breaks = xbreaks,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      name = "P-Na (mmol/L)",
      limits = c(120, 160),
      breaks = seq(120, 160, by = 10),
      sec.axis = sec_axis(
        ~ . - 120,
        name = "P-Glucose (mmol/L)",
        breaks = seq(0, 40, by = 10)
      )
    ) +
    labs(title = "P-Na and P-Glucose") +
    mytheme

  p4 <- ggplot(lab_wide, aes(x = TIME_h, y = Osm)) +
    geom_line(colour = "black", linewidth = 0.9, na.rm = TRUE) +
    geom_point(colour = "black", size = 1.8, na.rm = TRUE) +
    scale_x_continuous(
      name = "Time from first BES event (h)",
      limits = c(0, xmax),
      breaks = xbreaks,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      name = "Osmolality (mOsm/L)",
      limits = c(250, 350),
      breaks = seq(250, 350, by = 20)
    ) +
    labs(title = "Effective plasma osmolality")+
    mytheme

  list(
    infusion = p1,
    acid_base = p2,
    sodium_glucose = p3,
    osmolality = p4,
    lab_long = lab_long,
    lab_wide = lab_wide,
    events = events_case,
    duration_h = duration_h
  )
}

case1 <- make_case_plots(case_id(1L), 1)
case2 <- make_case_plots(case_id(2L), 2)

left_case <- cowplot::plot_grid(
  case1$infusion,
  case1$acid_base,
  case1$sodium_glucose,
  case1$osmolality,
  ncol = 2,
  rel_widths = c(1, 1),
  rel_heights = c(1.05, 1),
  labels = c("A", "B", "C", "D"),
  label_size = 14,
  hjust = -0.4,
  align = "hv"
)

right_case <- cowplot::plot_grid(
  case2$infusion,
  case2$acid_base,
  case2$sodium_glucose,
  case2$osmolality,
  ncol = 2,
  rel_widths = c(1, 1),
  rel_heights = c(1.05, 1),
  labels = c("A", "B", "C", "D"),
  label_size = 14,
  hjust = -0.4,
  align = "hv"
)

# -----------------------------
# Save the two illustrative cases separately
# -----------------------------

save_plot(
  left_case,
  "Figure3_Case1",
  11,
  8
)

save_plot(
  right_case,
  "Figure4_Case2",
  11,
  8
)

# Export EPS files for Critical Care Explorations

ggsave(
  filename = "Figure3_Case1.eps",
  path = file.path(root, "figures"),
  plot = left_case,
  device = grDevices::cairo_ps,
  width = 11,
  height = 8,
  units = "in",
  family = "Helvetica",
  onefile = FALSE,
  fallback_resolution = 1200
)

ggsave(
  filename = "Figure4_Case2.eps",
  path = file.path(root, "figures"),
  plot = right_case,
  device = grDevices::cairo_ps,
  width = 11,
  height = 8,
  units = "in",
  family = "Helvetica",
  onefile = FALSE,
  fallback_resolution = 1200
)

# -----------------------------
# Export plot data for provenance
# -----------------------------

figure3_plot_data <- bind_rows(
  case1$lab_long %>%
    mutate(
      case = 1,
      record_type = "laboratory"
    ),
  case2$lab_long %>%
    mutate(
      case = 2,
      record_type = "laboratory"
    )
)

out(
  figure3_plot_data,
  "derived/figure3_plot_data_v2.csv"
)

# -----------------------------
# Documentation
# -----------------------------

note(
  c(
    "# Figure 3 and Figure 4 validation and method",
    "The two approved illustrative cases are rendered as independent four-panel manuscript figures, each labelled A-D.",
    "Figure 3: Case 1.",
    "Figure 4: Case 2.",
    "Current validated presentation, serial laboratory and infusion sources are used.",
    "Presentation glucose, sodium, source osmolality, pH and bicarbonate are plotted at TIME_h = 0.",
    "When a presentation value exists, a serial value within one minute of TIME_h = 0 is omitted to avoid duplicate baseline measurements.",
    "Infusion panels use exact documented event times and geom_step(direction='hv').",
    "The acid-base panels contain pH and HCO3 only. Laboratory panels connect measured values without smoothing or interpolation.",
    "The historical illustrative CSV is not read.",
    "Each case uses the historical four-panel visual structure: infusion rates, acid-base recovery, sodium/glucose, and osmolality.",
    "Secondary-axis transformations are used only for display and do not alter source data.",
    "Rendered outputs: Figure3_Case1 and Figure4_Case2."
  ),
  "qc/figure3_render_status_v2.md"
)
