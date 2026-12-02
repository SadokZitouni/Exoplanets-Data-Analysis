
# 01_scraping.R: Open Exoplanet Catalogue, complete scrape
# -> exoplanetes_oec/liste_planetes.csv, planetes_complet.csv, etoiles.csv


# ---- 0. Setup
# install.packages(c("tidyverse", "rvest", "xml2", "httr2", "robotstxt"))
library(tidyverse)   # includes lubridate
library(rvest)
library(xml2)
library(httr2)
library(robotstxt)

base_dir <- "exoplanetes_oec"
page_dir <- file.path(base_dir, "pages_systemes")
dir.create(page_dir, recursive = TRUE, showWarnings = FALSE)

site        <- "https://openexoplanetcatalogue.com"
user_agent  <- "Student project, ESSAI (your.email@example.com)"
max_planets <- Inf     # Inf = whole catalogue. A number stops the crawl once that many planets are covered.


# ---- 2. Helpers
fetch_url <- function(url, path, pause = TRUE) {
  gone <- paste0(path, ".gone")
  if (file.exists(path)) return(invisible(TRUE))
  if (file.exists(gone)) return(invisible(FALSE))
  if (pause) Sys.sleep(runif(1, 2, 4))                    # polite delay
  resp <- request(url) |>
    req_user_agent(user_agent) |>
    req_retry(max_tries = 3) |>
    req_error(is_error = \(r) FALSE) |>
    req_perform()
  status <- resp_status(resp)
  if (status %in% c(404, 410)) { writeLines("gone", gone); return(invisible(FALSE)) }
  if (status != 200) { message("  HTTP ", status, ": ", url); return(invisible(FALSE)) }
  writeLines(resp_body_string(resp), path)
  invisible(TRUE)
}

snake <- function(x) {
  x |> str_to_lower() |> str_replace_all("[^a-z0-9]+", "_") |> str_remove_all("^_|_$")
}

# Values look like "0.167 +0.009 -0.007", "2.24 ±0.05", "< 1.85", "( 9.3 +1.2 -1.1 )·10-4", "N/A".
parse_measure <- function(x) {
  x     <- str_squish(str_replace_all(as.character(x), "\u2212", "-"))
  x[x %in% c("N/A", "")] <- NA
  expo  <- as.numeric(str_match(x, "[\u00b7\u22c5\u00d7]\\s*10\\s*(-?[0-9]+)\\s*$")[, 2])
  core  <- x |> str_remove("\\s*[\u00b7\u22c5\u00d7].*$") |> str_remove_all("[()]") |> str_squish()
  limit <- str_extract(core, "^[<>]")
  core  <- str_remove(core, "^[<>]\\s*")
  scale <- ifelse(is.na(expo), 1, 10^expo)
  pm    <- as.numeric(str_match(core, "\u00b1\\s*([0-9.]+)")[, 2])
  asym  <- str_match(core, "\\+\\s*([0-9.]+)\\s*-\\s*([0-9.]+)")
  tibble(
    value    = as.numeric(str_extract(core, "^-?[0-9.]+")) * scale,
    err_up   = coalesce(pm, as.numeric(asym[, 2])) * scale,
    err_down = coalesce(pm, as.numeric(asym[, 3])) * scale,
    limit    = limit
  )
}

add_measures <- function(df, cols) {
  for (col in intersect(cols, names(df))) {
    m <- parse_measure(df[[col]])
    df[[paste0(col, "_value")]]    <- m$value
    df[[paste0(col, "_err_up")]]   <- m$err_up
    df[[paste0(col, "_err_down")]] <- m$err_down
    df[[paste0(col, "_limit")]]    <- m$limit
  }
  df
}

# ---- 3. Stage 1: the full planet list (one request) --------------------
listing_path <- file.path(base_dir, "listing.html")
fetch_url(paste0(site, "/systems/"), listing_path, pause = FALSE)

listing_tables <- read_html(listing_path, encoding = "UTF-8") |>
  html_elements("table") |>
  html_table()
if (length(listing_tables) == 0) stop("No table found on /systems/: the page layout changed.")
listing_raw <- listing_tables[[which.max(map_int(listing_tables, nrow))]]
if (ncol(listing_raw) < 7) stop("Unexpected number of columns on /systems/.")

solar_system <- c("Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn",
                  "Uranus", "Neptune", "Pluto")

listing <- listing_raw[, 1:7] |>
  set_names(c("planet", "mass_mjup", "radius_rjup", "mass_mearth", "radius_rearth",
              "n_planets_system", "n_stars_system")) |>
  mutate(across(everything(), \(x) na_if(str_squish(as.character(x)), ""))) |>
  filter(planet != "Primary planet name") |>
  mutate(is_solar_system = planet %in% solar_system) |>
  add_measures(c("mass_mjup", "radius_rjup", "mass_mearth", "radius_rearth"))

write_csv(listing, file.path(base_dir, "liste_planetes.csv"))
message("Planets in the catalogue list: ", nrow(listing))

# ---- 4. Page parsing helpers ------------------------------------------
page_tables <- function(path) {
  read_html(path, encoding = "UTF-8") |> html_elements("table") |> html_table()
}
first_col_has <- function(t, label) {
  ncol(t) >= 2 && any(str_detect(as.character(t[[1]]), fixed(label)), na.rm = TRUE)
}

# One table with parameters as rows and objects (planets/stars) as columns -> one row per object
entity_table <- function(t) {
  t <- as_tibble(t, .name_repair = "minimal")
  names(t)[1] <- "param"
  t |>
    mutate(across(everything(), as.character)) |>
    pivot_longer(-param, names_to = "entity", values_to = "value") |>
    mutate(param = snake(param), value = na_if(str_squish(value), "")) |>
    pivot_wider(names_from = param, values_from = value, values_fn = \(x) x[[1]])
}

planets_in_page <- function(path) {
  pl <- keep(page_tables(path), \(t) first_col_has(t, "Discovery method"))
  if (length(pl) == 0) return(character())
  names(pl[[1]])[-1]
}

parse_system_page <- function(path) {
  tabs <- page_tables(path)
  sys_t <- keep(tabs, \(t) ncol(t) == 2 && first_col_has(t, "Primary system name"))
  pl_t  <- keep(tabs, \(t) first_col_has(t, "Discovery method"))
  st_t  <- keep(tabs, \(t) first_col_has(t, "Spectral type") && !first_col_has(t, "Discovery method"))
  if (length(sys_t) == 0 || length(pl_t) == 0) return(NULL)
  
  sys <- entity_table(sys_t[[1]]) |> select(-entity)
  planets <- entity_table(pl_t[[1]]) |> rename(planet = entity) |> bind_cols(sys)
  stars <- if (length(st_t) > 0) {
    entity_table(st_t[[1]]) |> rename(star = entity) |>
      bind_cols(select(sys, any_of("primary_system_name")))
  } else tibble()
  list(planets = planets, stars = stars)
}

slug <- function(x) str_replace_all(x, "[^A-Za-z0-9._+-]+", "_")

# ---- 5. Stage 2: one page per system
covered <- list.files(page_dir, pattern = "\\.html$", full.names = TRUE) |>
  map(planets_in_page) |> unlist() |> as.character() |> unique()

targets <- listing$planet[!listing$is_solar_system]
message("Already covered by saved pages: ", length(covered), " / ", length(targets), " planets")
n_empty <- 0

for (nm in targets) {
  if (length(covered) >= max_planets) break
  if (nm %in% covered) next
  
  path <- file.path(page_dir, paste0(slug(nm), ".html"))
  url  <- paste0(site, "/planet/", URLencode(nm, reserved = TRUE))
  message(sprintf("[%d / %d planets covered] %s", length(covered), length(targets), nm))
  
  ok <- tryCatch(fetch_url(url, path),
                 error = \(e) { message("  Failed: ", conditionMessage(e)); FALSE })
  if (!isTRUE(ok) || !file.exists(path)) next
  
  found <- planets_in_page(path)
  if (length(found) == 0) {
    n_empty <- n_empty + 1
    if (n_empty >= 3) {
      stop("Could not read the planets table on 3 pages in a row (last: ", url,
           "). The page layout differs from what this script expects. Stop here and send me this message.")
    }
  } else {
    n_empty <- 0
    covered <- union(covered, found)
  }
}

# ---- 6. Parse all saved system pages
files  <- list.files(page_dir, pattern = "\\.html$", full.names = TRUE)
parsed <- files |> set_names(basename(files)) |> map(parse_system_page) |> compact()

planets_all <- parsed |> map("planets") |> list_rbind(names_to = "source_file") |>
  distinct(primary_system_name, planet, .keep_all = TRUE)
stars_all <- parsed |> map("stars") |> list_rbind(names_to = "source_file") |>
  distinct(primary_system_name, star, .keep_all = TRUE)

planets_all <- planets_all |>
  add_measures(c("mass_mjup", "mass_mearth", "radius_rjup", "radius_rearth",
                 "orbital_period_days", "semi_major_axis_au", "eccentricity",
                 "equilibrium_temperature_k", "distance_parsec", "distance_lightyears")) |>
  mutate(discovery_year = as.integer(discovery_year),
         last_updated   = ymd(last_updated_yy_mm_dd))

stars_all <- stars_all |>
  add_measures(c("mass_msun", "radius_rsun", "age_gyr", "metallicity_fe_h",
                 "temperature_k", "visual_magnitude"))

write_csv(planets_all, file.path(base_dir, "planetes_complet.csv"))
write_csv(stars_all,   file.path(base_dir, "etoiles.csv"))

# ---- 7. Quality overview
message("Planets scraped from system pages: ", nrow(planets_all),
        " (list says ", sum(!listing$is_solar_system), ")")
message("Pages that returned 404: ", length(list.files(page_dir, pattern = "\\.gone$")))

glimpse(planets_all)
planets_all |> count(discovery_method, sort = TRUE)
planets_all |> count(planet) |> filter(n > 1)                                          # duplicates
setdiff(listing$planet[!listing$is_solar_system], planets_all$planet) |> head(20)      # not matched