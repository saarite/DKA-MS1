# Within-patient effective osmolality range: supplementary manuscript summary using Figure 2 plot data.
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")
osm_range_summary <- read_csv(file.path(root, "derived/figure2_plot_data.csv"),
         show_col_types = FALSE) %>%
  filter(variable == "Osm", !is.na(value)) %>%
  group_by(ptid) %>%
  summarise(
    osm_range = max(value) - min(value),
    .groups = "drop"
  ) %>%
  summarise(
    n = n(),
    median = median(osm_range),
    Q1 = quantile(osm_range, 0.25),
    Q3 = quantile(osm_range, 0.75),
    minimum = min(osm_range),
    maximum = max(osm_range)
  )

out(osm_range_summary, "outputs/osmolality_range_summary.csv")
print(osm_range_summary)
