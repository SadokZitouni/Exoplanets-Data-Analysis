
# 02_cleaning_analysis.R:
# Inputs : exoplanetes_oec/planetes_complet.csv, etoiles.csv, liste_planetes.csv
# Outputs: exoplanetes_oec/planetes_propres.csv, etoiles_propres.csv, cleaning_log.csv
# The raw data (raw) is never modified.


library(tidyverse)

# ---- 0. Settings
planets_csv <- "exoplanetes_oec/planetes_complet.csv"
stars_csv   <- "exoplanetes_oec/etoiles.csv"
listing_csv <- "exoplanetes_oec/liste_planetes.csv"
out_planets <- "exoplanetes_oec/planetes_propres.csv"
out_stars   <- "exoplanetes_oec/etoiles_propres.csv"
log_csv     <- "exoplanetes_oec/cleaning_log.csv"

min_group_size <- 30      # discovery methods with fewer planets are grouped as "other"
this_year      <- as.integer(format(Sys.Date(), "%Y"))

# Allowed ranges (values outside become NA and are counted in the log)
limits <- list(
  radius_rearth = c(0.1, 35),      # 35 Rearth is about 3.1 Rjup
  mass_mearth   = c(0.001, Inf),
  period_days   = c(0.05, 1e7),
  sma_au        = c(0.001, 1e4),
  teq_k         = c(0, 5000),
  dist_pc       = c(0, 3e4),
  year          = c(1988, this_year)
)
deuterium_limit_mjup <- 13         # above this, objects are brown dwarfs, not planets
mjup_to_mearth <- 317.83
rjup_to_rearth <- 11.209

# ---- 1. Cleaning log (one line per step)
cleaning_log <- tibble(step = character(), rows_before = integer(),
                       rows_after = integer(), values_set_na = integer(),
                       note = character())

log_step <- function(step, before, after, n_na = 0L, note = "") {
  cleaning_log <<- bind_rows(
    cleaning_log,
    tibble(step = step, rows_before = as.integer(before), rows_after = as.integer(after),
           values_set_na = as.integer(n_na), note = note)
  )
}

# ---- 2. Helpers 
to_num <- function(x, name) {
  out <- suppressWarnings(as.numeric(x))
  bad <- sum(!is.na(x) & is.na(out))
  if (bad > 0) message("  ", name, ": ", bad, " non-numeric values turned into NA")
  out
}

enforce_range <- function(df, col, lo, hi, hi_open = FALSE, tag = "") {
  if (!col %in% names(df)) { message("  (skipped, column not found: ", col, ")"); return(df) }
  x   <- df[[col]]
  bad <- !is.na(x) & (x < lo | if (hi_open) x >= hi else x > hi)
  if (any(bad)) df[[col]][bad] <- NA
  log_step(paste0(tag, "range: ", col), nrow(df), nrow(df), sum(bad),
           sprintf("allowed [%s, %s%s", lo, hi, if (hi_open) "[" else "]"))
  df
}

# Values with a < or > sign are bounds, not measurements: set value and errors to NA
drop_limits <- function(df, measures, tag = "") {
  for (v in measures) {
    val <- paste0(v, "_value"); lim <- paste0(v, "_limit")
    if (!all(c(val, lim) %in% names(df))) next
    is_lim <- !is.na(df[[lim]])
    n_na   <- sum(is_lim & !is.na(df[[val]]))
    df[[paste0(v, "_is_limit")]] <- is_lim
    df[[val]][is_lim] <- NA_real_
    for (e in intersect(paste0(v, c("_err_up", "_err_down")), names(df))) df[[e]][is_lim] <- NA_real_
    log_step(paste0(tag, "limit values set to NA: ", v), nrow(df), nrow(df), n_na,
             "value had a < or > sign")
  }
  df
}

# ---- 3. Load everything as text, then enforce types ourselves
raw <- read_csv(planets_csv, col_types = cols(.default = col_character()),
                show_col_types = FALSE)
message("Rows in the file: ", nrow(raw))
log_step("start: rows in the file", nrow(raw), nrow(raw))

measures  <- c("radius_rearth", "radius_rjup", "mass_mearth", "mass_mjup",
               "orbital_period_days", "semi_major_axis_au", "eccentricity",
               "equilibrium_temperature_k", "distance_parsec")
base_cols <- c("planet", "primary_system_name", "lists", "discovery_method",
               "discovery_year", "number_of_planets_in_system",
               "number_of_stars_in_system", "last_updated")
needed <- c(base_cols,
            paste0(rep(measures, each = 4), c("_value", "_err_up", "_err_down", "_limit")))

missing_cols <- setdiff(needed, names(raw))
if (length(missing_cols) > 0) stop("Columns missing from the CSV: ", toString(missing_cols))

df <- raw |> select(all_of(needed))

# Type constraints: numbers numeric, years and counts integer, dates Date, text trimmed
num_cols <- names(df)[str_detect(names(df), "_(value|err_up|err_down)$")]

df <- df |>
  mutate(
    across(all_of(num_cols), \(x) to_num(x, cur_column())),
    across(c(discovery_year, number_of_planets_in_system, number_of_stars_in_system),
           \(x) as.integer(to_num(x, cur_column()))),
    across(c(planet, primary_system_name, lists, discovery_method, ends_with("_limit")),
           \(x) na_if(str_squish(x), "")),
    discovery_method = str_to_lower(discovery_method),
    last_updated     = as.Date(last_updated, optional = TRUE)
  )

# ---- 4. Essential fields 
n0 <- nrow(df)
df <- df |> filter(!is.na(planet), !is.na(discovery_method))
log_step("dropped: no planet name or no discovery method", n0, nrow(df),
         note = "the discovery method is essential for the research question")

# ---- 5. Duplicates
n0 <- nrow(df)
df <- distinct(df)
log_step("dropped: exact duplicate rows", n0, nrow(df))

# Same planet written differently (case, spaces, hyphens) in the same system
df <- df |>
  mutate(planet_key = str_to_lower(str_remove_all(planet, "[^A-Za-z0-9]")))
n0 <- nrow(df)
df <- df |>
  arrange(desc(last_updated)) |>
  distinct(primary_system_name, planet_key, .keep_all = TRUE) |>
  arrange(planet)
log_step("dropped: same planet twice in a system", n0, nrow(df),
         note = "most recently updated row kept")

same_name_elsewhere <- df |> count(planet_key) |> filter(n > 1)
message("Planet names that appear in several systems (kept, check by hand): ",
        nrow(same_name_elsewhere))

# Does the number of rows per system match the catalogue's own count? (flag only)
df <- df |>
  group_by(primary_system_name) |>
  mutate(n_rows_system = n()) |>
  ungroup() |>
  mutate(flag_n_planets_mismatch = !is.na(primary_system_name) &
           !is.na(number_of_planets_in_system) &
           n_rows_system != number_of_planets_in_system)
log_step("flag: rows per system differ from the listed number of planets", nrow(df), nrow(df),
         sum(df$flag_n_planets_mismatch), "flagged only")

# ---- 6. Objects that are not confirmed planets
print(count(df, lists, sort = TRUE))     # look at these categories, then adjust bad_lists
bad_lists <- "(?i)retracted|controvers|candidate|false positive"
n0 <- nrow(df)
df <- df |> filter(!str_detect(coalesce(lists, ""), bad_lists))
log_step("dropped: retracted, controversial or candidate objects", n0, nrow(df),
         note = paste("pattern:", bad_lists))

# ---- 7. Limits (< or >) are bounds, not measurements 
df <- drop_limits(df, measures)

# ---- 8. Brown dwarfs: mass above the deuterium-burning limit
n0 <- nrow(df)
too_heavy <- (!is.na(df$mass_mjup_value)   & df$mass_mjup_value   > deuterium_limit_mjup) |
  (!is.na(df$mass_mearth_value) & df$mass_mearth_value > deuterium_limit_mjup * mjup_to_mearth)
df <- df[!too_heavy, ]
log_step("dropped: mass above 13 Mjup (brown dwarf regime)", n0, nrow(df),
         note = "IAU working definition of a planet")

# ---- 9. Range constraints
df <- df |>
  enforce_range("radius_rearth_value", limits$radius_rearth[1], limits$radius_rearth[2]) |>
  enforce_range("mass_mearth_value",   limits$mass_mearth[1],   limits$mass_mearth[2]) |>
  enforce_range("orbital_period_days_value", limits$period_days[1], limits$period_days[2]) |>
  enforce_range("semi_major_axis_au_value",  limits$sma_au[1],      limits$sma_au[2]) |>
  enforce_range("eccentricity_value", 0, 1, hi_open = TRUE) |>     # bound orbits: 0 <= e < 1
  enforce_range("equilibrium_temperature_k_value", limits$teq_k[1], limits$teq_k[2]) |>
  enforce_range("distance_parsec_value", limits$dist_pc[1], limits$dist_pc[2]) |>
  enforce_range("discovery_year", limits$year[1], limits$year[2]) |>
  enforce_range("number_of_planets_in_system", 1, 20) |>
  enforce_range("number_of_stars_in_system", 0, 10)               # 0 = free-floating planet

# Errors cannot be negative
for (cc in names(df)[str_detect(names(df), "_err_(up|down)$")]) {
  df <- enforce_range(df, cc, 0, Inf)
}

# Dates cannot be in the future
future <- !is.na(df$last_updated) & df$last_updated > Sys.Date()
df$last_updated[future] <- NA
log_step("range: last_updated", nrow(df), nrow(df), sum(future), "not after today")

# ---- 10. Consistency checks (flagged, not removed)
# 10a. The two unit columns must agree (Jupiter vs Earth units)
inconsistent <- function(a, b, factor, tol = 0.10) {
  !is.na(a) & !is.na(b) & abs(a * factor - b) / b > tol
}
df <- df |>
  mutate(
    flag_radius_units = inconsistent(radius_rjup_value, radius_rearth_value, rjup_to_rearth),
    flag_mass_units   = inconsistent(mass_mjup_value, mass_mearth_value, mjup_to_mearth)
  )
log_step("flag: Rjup and Rearth disagree by more than 10%", nrow(df), nrow(df),
         sum(df$flag_radius_units), "flagged only")
log_step("flag: Mjup and Mearth disagree by more than 10%", nrow(df), nrow(df),
         sum(df$flag_mass_units), "flagged only")

# 10b. Values on each planet page must match the catalogue's full list (checks the parser)
if (file.exists(listing_csv)) {
  listing <- read_csv(listing_csv, show_col_types = FALSE) |>
    filter(!is_solar_system) |>
    distinct(planet, .keep_all = TRUE) |>
    select(planet, listing_mass = mass_mearth_value, listing_radius = radius_rearth_value)
  
  df <- df |>
    left_join(listing, by = "planet") |>
    mutate(flag_differs_from_listing =
             (!is.na(mass_mearth_value) & !is.na(listing_mass) &
                abs(mass_mearth_value - listing_mass) / listing_mass > 0.05) |
             (!is.na(radius_rearth_value) & !is.na(listing_radius) &
                abs(radius_rearth_value - listing_radius) / listing_radius > 0.05)) |>
    select(-listing_mass, -listing_radius)
  log_step("flag: page values differ from the catalogue list by more than 5%", nrow(df), nrow(df),
           sum(df$flag_differs_from_listing), "flagged only; large counts mean a parsing problem")
}

# ---- 11. Derived variables
df <- df |>
  mutate(
    free_floating        = number_of_stars_in_system == 0,
    discovery_method_grp = fct_lump_min(factor(discovery_method), min = min_group_size,
                                        other_level = "other"),
    log10_radius_rearth  = log10(radius_rearth_value),
    log10_mass_mearth    = log10(mass_mearth_value),
    log10_period_days    = log10(orbital_period_days_value),
    has_radius = !is.na(radius_rearth_value),
    has_mass   = !is.na(mass_mearth_value),
    has_period = !is.na(orbital_period_days_value)
  )

# ---- 12. Statistical outliers (flagged, not removed)
# Extreme planets are real, so they are kept; the flag lets you test the effect.
flag_iqr <- function(x, k = 3) {
  l <- log10(x)
  q <- quantile(l, c(0.25, 0.75), na.rm = TRUE)
  i <- q[2] - q[1]
  !is.na(l) & (l < q[1] - k * i | l > q[2] + k * i)
}
df <- df |>
  mutate(
    outlier_radius = flag_iqr(radius_rearth_value),
    outlier_mass   = flag_iqr(mass_mearth_value),
    outlier_period = flag_iqr(orbital_period_days_value)
  )
log_step("flag: outliers (3 x IQR on log10 scale)", nrow(df), nrow(df),
         sum(df$outlier_radius | df$outlier_mass | df$outlier_period),
         "radius, mass or period; kept")

# ---- 13. Final validation (stops with an error if a constraint is broken)
stopifnot(
  nrow(df) > 0,
  anyDuplicated(df[c("primary_system_name", "planet_key")]) == 0,
  is.integer(df$discovery_year),
  all(df$discovery_year >= limits$year[1] & df$discovery_year <= limits$year[2], na.rm = TRUE),
  all(df$radius_rearth_value > 0, na.rm = TRUE),
  all(df$mass_mearth_value > 0, na.rm = TRUE),
  all(df$orbital_period_days_value > 0, na.rm = TRUE),
  all(df$eccentricity_value >= 0 & df$eccentricity_value < 1, na.rm = TRUE),
  all(df$last_updated <= Sys.Date(), na.rm = TRUE),
  all(df$radius_rearth_limit %in% c("<", ">", NA)),
  !any(is.na(df$planet)), !any(is.na(df$discovery_method))
)

# ---- 14. Save the planets table and report
planets_clean <- df
write_csv(planets_clean, out_planets)

# ---- 15. Stars table (cleaned separately)
# Not joined to the planets: in multi-star systems it is ambiguous which star a planet orbits.
if (file.exists(stars_csv)) {
  stars_raw <- read_csv(stars_csv, col_types = cols(.default = col_character()),
                        show_col_types = FALSE)
  star_measures <- c("mass_msun", "radius_rsun", "age_gyr", "metallicity_fe_h",
                     "temperature_k", "visual_magnitude")
  s_num <- names(stars_raw)[str_detect(names(stars_raw), "_(value|err_up|err_down)$")]
  
  stars <- stars_raw |>
    mutate(
      across(all_of(s_num), \(x) to_num(x, cur_column())),
      across(c(any_of(c("star", "primary_system_name", "spectral_type")), ends_with("_limit")),
             \(x) na_if(str_squish(x), ""))
    )
  log_step("stars: rows in the file", nrow(stars), nrow(stars))
  
  n0 <- nrow(stars)
  stars <- stars |> distinct() |>
    distinct(primary_system_name, star, .keep_all = TRUE)
  log_step("stars: dropped duplicates", n0, nrow(stars))
  
  stars <- drop_limits(stars, star_measures, tag = "stars: ") |>
    enforce_range("mass_msun_value",        0.01, 150,   tag = "stars: ") |>
    enforce_range("radius_rsun_value",      0.01, 2000,  tag = "stars: ") |>
    enforce_range("age_gyr_value",          0,    14,    tag = "stars: ") |>   # universe is about 13.8 Gyr
    enforce_range("metallicity_fe_h_value", -3,   1,     tag = "stars: ") |>
    enforce_range("temperature_k_value",    300,  6e4,   tag = "stars: ") |>
    enforce_range("visual_magnitude_value", -2,   30,    tag = "stars: ")
  
  write_csv(stars, out_stars)
}

write_csv(cleaning_log, log_csv)

# ---- 16. Report
print(cleaning_log, n = Inf, width = Inf)                      # what each step did
count(planets_clean, discovery_method, sort = TRUE)             # check the method labels
count(planets_clean, discovery_method_grp, sort = TRUE)         # groups used for tests
planets_clean |> summarise(across(c(has_radius, has_mass, has_period), sum),
                           has_radius_and_period = sum(has_radius & has_period),
                           rows = n())
planets_clean |> summarise(across(where(is.numeric), \(x) sum(is.na(x)))) |>
  pivot_longer(everything(), names_to = "column", values_to = "n_missing") |>
  filter(n_missing > 0) |> arrange(desc(n_missing))