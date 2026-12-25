
# Engler & Krone: Socioeconomic associations and diel variation in prey provisioning of urban Common Buzzards

# Edit only the CSV path in the import line below, then run sections in order.
# The full model analysis takes approximately three hours.
# Reference environment: R 4.5.2; package versions are listed in README_publication.md.

# 0) Packages, import and preparation -------------------------------------------------

library(tidyverse)
library(lubridate)
library(corrplot)
library(DHARMa)
library(mgcv)

# Load these namespaces before setting the seed; use :: below to avoid masked functions.
invisible(loadNamespace("spaMM"))
invisible(loadNamespace("MASS"))
invisible(loadNamespace("cowplot"))

options(scipen = 999, contrasts = c("contr.treatment", "contr.poly"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(123)

# Import text first, then convert numbers with base R to retain the exported precision.
public_data <- readr::read_csv("C:/Users/.../prey_items.csv",
                               col_types = cols(.default = col_character()), na = "NA", show_col_types = FALSE)

# Convert numeric columns and preserve the original row order.
public_data <- public_data |>
  mutate(
    item_id = as.integer(item_id),
    across(c(brood_size, age, datetime_unix, body_mass,
             starts_with("esix_"), starts_with("popden_"),
             starts_with("green_spaces_prop_")), as.numeric)
  ) |>
  arrange(item_id)

# Preserve the original factor order; site labels are anonymous.
# Unused01 is an unused original level, retained for exact import equivalence.
public_data <- public_data |>
  mutate(
    year = factor(year, levels = c("2019", "2020", "2021", "2022", "2023", "2024")),
    location = factor(location, levels = c("S", "A", "I", "T", "N", "B", "L", "O", "P", "Q", "U",
      "D", "J", "V", "C", "E", "K", "R", "F", "W", "M", "Unused01", "G", "H")),
    class = factor(class, levels = c("amphibians", "bird", "human_waste", "mammal", "reptiles",
      "Unidentified")),
    species = factor(species, levels = c("Amphibians", "Brown_Rat", "Carrier_Pigeon",
      "Common_Blackbird", "Common_Moorhen", "Common_Starling", "Common_Toad", "Eurasian_Jay",
      "Eurasian_Magpie", "Eurasian_Rabbit", "Eurasian_Red_Squirrel", "Eurasian_Wren",
      "European_Goldfinch", "European_Hedgehog", "European_Mole", "European_Robin", "Feral_Pigeon",
      "Great_Spotted_Woodpecker", "Great_Tit", "Hawfinch", "Hooded_Crow", "House_Sparrow",
      "human_waste", "Long-tailed_mice", "Mallard_duckling", "Muskrat", "Passerine_unidentified",
      "Pigeon_unidentified", "Raccoon", "Sand_Lizard", "Slow_Worm", "Snake_unidentified",
      "Song_Thrush", "Thrush_unidentified", "Unidentified", "Unidentified_mice", "Voles",
      "Wood_Pigeon", "Yellow-necked_Mouse")),
    species_group = factor(species_group, levels = c("amphibians", "Brown_Rat", "corvids",
      "Eurasian_Rabbit", "Eurasian_Red_Squirrel", "European_Mole", "human_waste",
      "Long-tailed_mice", "other", "passerines", "pigeons", "reptiles", "thrushes", "Unidentified",
      "Unidentified_mice", "Voles")),
    species_ident = factor(species_ident, levels = c("0", "1"))
  )

# Installation dates are needed for Tables 1 and S4.
territory_data <- public_data |>
  transmute(location_id, `Datum Anbringung` = as.Date(installation_date)) |>
  distinct()

# create dates and decimal hours from timestamps.
# location_id stays character here; the hourly models convert it to a factor later.
prey_table <- public_data |>
  mutate(
    datetime = as.POSIXct(datetime_unix, origin = "1970-01-01", tz = "Europe/Berlin"),
    Date = as.Date(datetime, tz = "Europe/Berlin"),
    hour = lubridate::hour(datetime) + lubridate::minute(datetime) / 60
  ) |>
  select(-datetime_unix, -installation_date)

sampling_summary <- prey_table |>
  group_by(location_id) |>
  summarise(
    n_items = n(), first_date = min(Date, na.rm = TRUE),
    last_date = max(Date, na.rm = TRUE),
    recording_span_days = as.integer(last_date - first_date) + 1L,
    .groups = "drop"
  )

stopifnot(nrow(prey_table) == 2625L,
          n_distinct(prey_table$location) == 23L,
          n_distinct(prey_table$location_id) == 40L,
          all(sampling_summary$recording_span_days >= 5L))

# Folders for the tables and figures saved at the end of the script.
output_dir <- "outputs"
table_dir <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# 1) Diet composition ------------------------------------------------------------------------------------------------

# Table 1: summary of sampling effort 

## annual summary of sampling effort

## Sampling effort per nest-year
sampling_effort <-
  prey_table |>
  mutate(photo_date = as.Date(Date, tz = "Europe/Berlin")) |>
  summarise(n_items = n(),
            last_prey_date = max(photo_date), .by = c(location_id, year)) |>
  left_join(
    territory_data |>
      transmute(location_id, installation = as.Date(`Datum Anbringung`, tz = "Europe/Berlin")) |>
      distinct(), by = "location_id", relationship = "many-to-one") |>
  mutate(observation_days = as.integer(last_prey_date - installation) + 1L)


## Annual summary
table_1_annual <-
  sampling_effort |>
  summarise(
    n_nest_years = n(),
    total_days = paste0(sum(observation_days), " (", min(observation_days), "-", max(observation_days), ")"),
    total_items = paste0(sum(n_items), " (", min(n_items), "-", max(n_items), ")"),.by = year) |>
  arrange(year)

print(table_1_annual)

## Total summary
table_1_total <-
  sampling_effort |>
  summarise(n_nest_years = n(),
            total_days = paste0(sum(observation_days), " (",min(observation_days), "-", max(observation_days), ")"),
            total_items = paste0(sum(n_items), " (", min(n_items), "-", max(n_items), ")"))

print(table_1_total)

# number of unique nest locations, 
length(unique(prey_table$location))

# Table S1: Prey composition by number and biomass -----------------------------------------------------------------------

levels(prey_table$class)
levels(prey_table$species_group)

species_table <-
    rbind(
      prey_table |> group_by(species) |> 
        summarise(class = unique(class), n = n()) |> 
        mutate(prop_class = 100*round(n/sum(n),3), .by = "class") |> 
        mutate(prop_total = 100*round(n/sum(n),3)) |> 
        arrange(class, species) |> 
        select(class, species, n, prop_class, prop_total) |> arrange(class, species),
      prey_table |> group_by(class) |> 
        summarise(species = NA,
                  class = unique(class), n = n()) |> 
        mutate(prop_class = 100*round(n/sum(n),3), .by = "class") |> 
        mutate(prop_total = 100*round(n/sum(n),3)) |> 
        arrange(class, species) |> 
        select(class, species, n, prop_class, prop_total) |> arrange(class, species),
      prey_table |>
        summarise(species = "z_total",
                  class = "z_total", n = n()) |> 
        mutate(prop_class = 100*round(n/sum(n),3)) |> 
        mutate(prop_total = 100*round(n/sum(n),3)) |> 
        select(class, species, n, prop_class, prop_total) |> arrange(class, species)) |> 
  arrange(class, species)


body_mass <-
  rbind(
    prey_table |> group_by(species) |> 
      summarise(class = unique(class), body_mass = sum(body_mass)) |> 
      mutate(prop_mass_class = 100*round(body_mass/sum(body_mass, na.rm = T),3), .by = "class") |> 
      mutate(prop_mass_total = 100*round(body_mass/sum(body_mass, na.rm = T),3)) |> 
      arrange(class, species) |> 
      select(class, species, body_mass, prop_mass_class, prop_mass_total) |> arrange(class, species),
    prey_table |> group_by(class) |> 
      summarise(species = NA, class = unique(class), body_mass = sum(body_mass)) |> 
      mutate(prop_mass_class = 100*round(body_mass/sum(body_mass, na.rm = T),3), .by = "class") |> 
      mutate(prop_mass_total = 100*round(body_mass/sum(body_mass, na.rm = T),3)) |> 
      arrange(class, species) |> 
      select(class, species, body_mass, prop_mass_class, prop_mass_total) |> arrange(class, species),
    prey_table |> 
      summarise(species = "z_total", class = "z_total", body_mass = sum(body_mass, na.rm = T)) |> 
      mutate(prop_mass_class = 100*round(body_mass/sum(body_mass, na.rm = T),3), .by = "class") |> 
      mutate(prop_mass_total = 100*round(body_mass/sum(body_mass, na.rm = T),3)) |> 
      arrange(class, species) |> 
      select(class, species, body_mass, prop_mass_class, prop_mass_total) |> arrange(class, species)) |> 
  mutate(body_mass_kg = round(body_mass/1000, 2)) |> 
  select(class, species, body_mass_kg, prop_mass_class, prop_mass_total) |> 
  arrange(class, species)

species_table_full <- # Table S1
  species_table |> 
  left_join(body_mass, by = c("class", "species")) |> 
  filter(!(class == "human_waste" & is.na(species))) |> 
  filter(!(class == "Unidentified" & is.na(species)))

species_table_full |> print(n = 69)

# Figure S2: Occurence of prey groups in nest-years  -----------------------------------------------------------------------

species_occurrence <-
  prey_table |>
  mutate(occurrence_group = case_when(
    species == "Brown_Rat" ~ "Brown_Rat",
    species == "Eurasian_Rabbit" ~ "Eurasian_Rabbit",
    species %in% c("Long-tailed_mice", "Yellow-necked_Mouse") ~ "Long_tailed_mice",
    species == "Voles" ~ "voles",
    species == "European_Mole" ~ "mole",
    class == "bird" ~ "bird",
    is.na(species) | species == "Unidentified" ~ NA_character_,
    TRUE ~ "other")) |>
  summarise(across(occurrence_group,list(
    Brown_Rat = ~ any(.x == "Brown_Rat", na.rm = TRUE),
    Eurasian_Rabbit = ~ any(.x == "Eurasian_Rabbit", na.rm = TRUE),
    Long_tailed_mice = ~ any(.x == "Long_tailed_mice", na.rm = TRUE),
    voles = ~ any(.x == "voles", na.rm = TRUE),
    mole = ~ any(.x == "mole", na.rm = TRUE),
    bird = ~ any(.x == "bird", na.rm = TRUE),
    other = ~ any(.x == "other", na.rm = TRUE)),.names = "{.fn}"), .by = location_id) |>
  pivot_longer(cols = -location_id, names_to = "species", values_to = "present") |>
  summarise(n_present = sum(present),
            n_nest_years = n(),
            proportion = mean(present), .by = species) |>
  mutate(species = factor(species, levels = c( "Brown_Rat", "Eurasian_Rabbit", "Long_tailed_mice", "voles", "mole", "bird", "other"),
                          labels = c("Brown rat", "European rabbit", "Long-tailed mice",
                                     "Voles", "European mole", "Birds", "Other")))

# Check counts and denominator
species_occurrence |> arrange(species) |> print()

figure_S2 <-
  ggplot(species_occurrence, aes(x = species, y = proportion * 100, fill = species)) +
  geom_col(alpha = 0.7, colour = "grey35", linewidth = 0.2) +
  scale_y_continuous(name = "Occurrence in nest-years (%)",breaks = seq(0, 100, 10), limits = c(0, 100)) +
  scale_fill_manual(values = c("#D55E00", "#E69F00", "#009E73", "#56B4E9", "#CC79A7", "#0072B2", "#999999")) +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.15),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "grey35"),
        axis.title = element_text(size = 13),
        axis.title.y = element_text(size = 12),
        axis.text = element_text(size = 12),
        plot.margin = margin(10, 15, 10, 10),
        legend.position = "none") +
  labs(x = "Prey group")

figure_S2

# occurence of human food waste
prey_table |> filter(class == "human_waste") |> distinct(location, year) |> summarise(n_nest_years_with_food_waste = n())

# Figure 1: prey composition by class ----------------------------------------------------------------------------------------

panel_colours_prey <- c(
  "mammal" = "#007F82",
  "bird" = "#5865A3",
  "amphibians" = "#426A8C",
  "reptiles" = "#347A5A",
  "human_waste" = "#B46A4C",
  "Unidentified" = "#934C66")

figure_1a <-
prey_table |> summarise(n = n(), .by = c("location_id", "class")) |> 
  complete(location_id, class, fill = list(n = 0)) |> 
  mutate(class = fct_relevel(class, "mammal", "bird", "amphibians", "reptiles","human_waste", "Unidentified")) |> 
  ggplot(aes(class, n, group = class, colour = class))+
  geom_point(colour = "grey", alpha = 0.5, shape = 21, position = position_jitter(width = 0.2, height = 0, seed = 123)) + 
  stat_summary(fun.min = ~ quantile(.x, 0.25, na.rm = TRUE), fun.max = ~ quantile(.x, 0.75, na.rm = TRUE), geom = "linerange", linewidth = 1.5)+
  stat_summary(fun = median, geom = "point", size = 2.5) +
  scale_x_discrete(name = "", labels = c("mammals", "birds", "amphibians", "reptiles", "food waste", "unidentified"))+
  scale_y_continuous(name = "Number of prey items", breaks = seq(0,120,30))+
  theme_classic()+
  theme(legend.position = "none")+
  scale_colour_manual(values = panel_colours_prey)

figure_1b <-
prey_table |> summarise(n = n(), .by = c("location_id", "class")) |> 
  mutate(prop = round(n/sum(n), 2), .by = "location_id") |>
  complete(location_id, class, fill = list(n = 0, prop= 0)) |> 
  mutate(class = fct_relevel(class, "mammal", "bird", "amphibians", "reptiles","human_waste", "Unidentified")) |> 
  ggplot(aes(class, prop, group = class, colour = class))+
  geom_point(colour = "grey", alpha = 0.5, shape = 21, position = position_jitter(width = 0.2, height = 0, seed = 123)) + 
  stat_summary(fun.min = ~ quantile(.x, 0.25, na.rm = TRUE), fun.max = ~ quantile(.x, 0.75, na.rm = TRUE), geom = "linerange", linewidth = 1.5)+
  stat_summary(fun = median, geom = "point", size = 2.5) +
  scale_x_discrete(name = "", labels = c("mammals", "birds", "amphibians", "reptiles", "food waste", "unidentified"))+
  scale_y_continuous(name = "Proportion by number")+
  theme_classic()+
  theme(legend.position = "none")+
  scale_colour_manual(values = panel_colours_prey)

figure_1c <-
prey_table |> filter(!is.na(body_mass)) |>
  summarise(body_mass = sum(body_mass)/1000, .by = c("location_id", "class")) |> 
  complete(location_id, class, fill = list(body_mass = 0)) |>
  mutate(prop = round(body_mass/sum(body_mass), 2), .by = "location_id") |> 
  mutate(class = fct_relevel(class, "mammal", "bird", "amphibians", "reptiles","human_waste", "Unidentified")) |> 
  mutate(body_mass = ifelse(class == "Unidentified", NA, body_mass)) |> 
  ggplot(aes(class, body_mass, group = class, colour = class))+
  geom_point(colour = "grey", alpha = 0.5, shape = 21, position = position_jitter(width = 0.2, height = 0, seed = 123)) + 
  stat_summary(fun.min = ~ quantile(.x, 0.25, na.rm = TRUE), fun.max = ~ quantile(.x, 0.75, na.rm = TRUE), geom = "linerange", linewidth = 1.5)+
  stat_summary(fun = median, geom = "point", size = 2.5) +
  scale_x_discrete(name = "Prey class", labels = c("mammals", "birds", "amphibians", "reptiles", "food waste", "unidentified"))+
  scale_y_continuous(name = "Cumulative prey biomass [kg]", breaks = seq(0,50,10))+
  theme_classic()+
  theme(legend.position = "none")+
  scale_colour_manual(values = panel_colours_prey)

figure_1d <-
  prey_table |> filter(!is.na(body_mass)) |>
  summarise(body_mass = sum(body_mass)/1000, .by = c("location_id", "class")) |> 
  complete(location_id, class, fill = list(body_mass = 0)) |>
  mutate(prop = round(body_mass/sum(body_mass), 2), .by = "location_id") |> 
  mutate(class = fct_relevel(class, "mammal", "bird", "amphibians", "reptiles","human_waste", "Unidentified")) |> 
  mutate(prop = ifelse(class == "Unidentified", NA, prop)) |> 
  ggplot(aes(class, prop, group = class, colour = class))+
  geom_point(colour = "grey", alpha = 0.5, shape = 21, position = position_jitter(width = 0.2, height = 0, seed = 123)) + 
  stat_summary(fun.min = ~ quantile(.x, 0.25, na.rm = TRUE), fun.max = ~ quantile(.x, 0.75, na.rm = TRUE), geom = "linerange", linewidth = 1.5)+
  stat_summary(fun = median, geom = "point", size = 2.5) +
  scale_x_discrete(name = "Prey class", labels = c("mammals", "birds", "amphibians", "reptiles", "food waste", "unidentified"))+
  scale_y_continuous(name = "Proportion by biomass")+
  theme_classic()+
  theme(legend.position = "none")+
  scale_colour_manual(values = panel_colours_prey)


figure_1 <- cowplot::plot_grid(figure_1a, figure_1b, figure_1c, figure_1d, labels = "auto", nrow = 2)
print(figure_1)

## all numbers in text under 3.1 are found in Table 1

## number and biomass of voles and long-tailed mice combined
species_table_full |> 
  filter(species %in% c("Long-tailed_mice", "Voles", "Yellow-necked_Mouse", "Unidentified_mice")) |> 
  summarise(n = sum(n),
            prop = sum(prop_total),
            prop_mass = sum(prop_mass_total))

# Figure S3: identification rate by time of the day ------------------------------------------------------------------------------------

identification_data <-
  prey_table |>
  filter(!is.na(species), !is.na(hour), species != "human_waste") |>
  mutate(identified = as.integer(species != "Unidentified"), hour_bin = floor(hour))

identification_hourly <-
  identification_data |>
  summarise(n_items = n(),
            n_identified = sum(identified),
            prop_identified = mean(identified), .by = hour_bin)

figure_S3 <- ggplot(identification_hourly, aes(x = hour_bin + 0.5, y = prop_identified)) +
  geom_line(colour = "grey50") +
  geom_point(aes(size = n_items), colour = "seagreen4") +
  scale_x_continuous(name = "Time of day (CEST)", breaks = seq(4, 22, 2)) +
  scale_y_continuous(name = "Proportion identified", limits = c(0, 1)) +
  labs(size = "Recorded prey items") +
  theme_classic()

print(figure_S3)

identification_hourly |>
  summarise(min_percent = 100 * min(prop_identified, na.rm = TRUE),
            max_percent = 100 * max(prop_identified, na.rm = TRUE))

# Table S4: Monitoring effort on the nest-year level  -----------------------------------------------------------------------

# inspect age at delivery
hist(prey_table$age)

table_S4 <-
  prey_table |>
  mutate(photo_date = as.Date(Date, tz = "Europe/Berlin")) |>
  arrange(location_id, photo_date, datetime) |>
  summarise(
    year = first(year),
    location = first(location),
    n_items = n(),
    brood_size = first(brood_size),
    first_prey_date = first(photo_date),
    last_prey_date = last(photo_date),
    age_first_prey = first(age),
    age_last_prey = last(age),
    .by = location_id) |>
  left_join(
    territory_data |>transmute( location_id,
                                installation = as.Date(`Datum Anbringung`, tz = "Europe/Berlin")) |>
      distinct(), by = "location_id", relationship = "many-to-one") |>
  mutate(
    observation_days = as.integer(last_prey_date - installation) + 1L,
    age_installation = age_first_prey - as.numeric(first_prey_date - installation),
    age_range = if_else(
      is.na(age_installation) | is.na(age_last_prey), NA_character_,
      paste0(age_installation, "-", age_last_prey)),
    # Original inferred label: this is not a verified battery-failure record.
    stop_reason = if_else(age_last_prey > 46, "provisioning ended", "battery",)) |>
  arrange(year, location, location_id) |>
  mutate(location = factor(location, levels = unique(location),labels = LETTERS[seq_len(length(unique(location)))])) |>
  select(year, location, observation_days, n_items, brood_size, age_range, stop_reason)

print(table_S4, n = 50)


# mean sd for minimum age at camera installation
installation_age <-
  prey_table |>
  mutate(photo_date = as.Date(Date, tz = "Europe/Berlin")) |>
  arrange(location_id, photo_date, datetime) |>
  summarise(first_prey_date = first(photo_date),
            age_first_prey = first(age), .by = location_id) |>
  left_join(territory_data |>
              transmute(location_id, installation = as.Date(`Datum Anbringung`, tz = "Europe/Berlin")) |>
              distinct(), by = "location_id",  relationship = "many-to-one") |>
  mutate(age_installation = age_first_prey - as.numeric(first_prey_date - installation))

installation_age |>
  summarise(
    n_missing = sum(is.na(age_installation)),
    mean_age = mean(age_installation, na.rm = TRUE),
    sd_age = sd(age_installation, na.rm = TRUE),
    min_age = min(age_installation, na.rm = TRUE),
    max_age = max(age_installation, na.rm = TRUE))


# 2) Environmental associations with diet diversity ------------------------------------------------------------------------------------------

# create new prey categories for diversity analysis
prey_table <-
  prey_table |>
  mutate(prey_category = case_when(
      species %in% c("Unidentified_mice", "Long-tailed_mice", "Yellow-necked_Mouse", "Voles") ~ "Mice and voles",
      species %in% c("Passerine_unidentified", "Thrush_unidentified", "Common_Blackbird", "Hooded_Crow", "House_Sparrow",
        "Common_Starling", "Eurasian_Magpie", "Eurasian_Jay", "Song_Thrush", "European_Goldfinch", "European_Robin",
        "Great_Tit", "Eurasian_Wren", "Hawfinch") ~ "Passerines",
      species %in% c("Pigeon_unidentified", "Wood_Pigeon", "Feral_Pigeon", "Carrier_Pigeon") ~ "Pigeons",
      class == "amphibians" ~ "Amphibians",
      class == "reptiles" ~ "Reptiles",
      species %in% c("Unidentified", "human_waste") ~ NA_character_,
      species_ident == "1" ~ as.character(species), # Retain other identified species separately
      TRUE ~ NA_character_))

# Check category membership and counts
prey_table |>
  count(prey_category, species, sort = TRUE) |>
  print(n = Inf)

# summarise for each nest
diversity_summary <-
  prey_table |> filter(!is.na(prey_category)) |>
  count(location_id, prey_category, name = "n") |>
  group_by(location_id) |>
  mutate(p = n / sum(n)) |>
  summarise(n_diversity = sum(n),
            shannon = -sum(p * log(p)),
            simpson = 1 - sum(p^2),
            category_richness = n(), .groups = "drop")

# final summary
prey_summary <-
  prey_table |>
  group_by(location_id) |>
  summarise(location = first(location),
            year = first(year),
            n_items = n(),
            n_unidentified = sum(is.na(species) | species == "Unidentified"),
            n_food_waste = sum(class == "human_waste", na.rm = TRUE),
            across(c(esix_500, popden_500, green_spaces_prop_500,
                     esix_1000, popden_1000, green_spaces_prop_1000,
                     esix_2000, popden_2000, green_spaces_prop_2000), first), .groups = "drop") |>
  left_join(diversity_summary, by = "location_id") |>
  mutate(location = factor(location),
         year = factor(year),
         prop_included = n_diversity / n_items,
         prop_unidentified = n_unidentified / n_items)

# Prepare complete cases for both models
model_data <-
  prey_summary |>rename(n_prey_total = n_items, n_prey_for_diversity = n_diversity) |>
  filter(!is.na(n_prey_for_diversity), n_prey_for_diversity > 0,
         if_all(c(shannon, esix_500, popden_500, green_spaces_prop_500, year, location),~ !is.na(.x))) |>
  mutate(log_n_prey = log(n_prey_for_diversity),across(c(esix_500, popden_500, green_spaces_prop_500),
      ~ as.numeric(scale(.x)),.names = "{.col}_z"))

model_data |>
  summarise(n_nest_years = n(),
    n_locations = n_distinct(location),
    n_years = n_distinct(year),
    min_prey_for_diversity = min(n_prey_for_diversity),
    median_prey_for_diversity = median(n_prey_for_diversity),
    max_prey_for_diversity = max(n_prey_for_diversity),
    n_prey_total = sum(n_prey_for_diversity))

model_data |>
  summarise(min_H = min(shannon),
            max_H = max(shannon),
           mean_H = mean(shannon),
             sd_H = sd(shannon))

## Simpson’s diversity index (1 − D): 0-1, 1 = high diversity

# model 1) main prey diversity model (500m) --------------------------------------------------------------------------------------------------------------

# Supplementary Figure S5: Predictor correlation ----------------------------------------------------------------------------------------------------------

corrplot.mixed(cor(model_data |> dplyr::select(popden_500, esix_500,green_spaces_prop_500,
                                               popden_1000, esix_1000,green_spaces_prop_1000,
                                               popden_2000, esix_2000,green_spaces_prop_2000, log_n_prey),
    method = "pearson"), tl.pos = "lt", tl.cex = 1, number.cex = 0.8, addCoefasPercent = FALSE)

# Full model: environmental predictors + sampling effort
set.seed(123)
model_shannon <- 
  spaMM::fitme(shannon ~ esix_500_z + popden_500_z + green_spaces_prop_500_z + log_n_prey + (1 | year) + (1 | location),
               data = model_data, family = gaussian(), method = "ML")

# Null model: retain sampling effort and the same random effects
set.seed(123)
model_shannon_null <- 
  spaMM::fitme(shannon ~ log_n_prey +(1 | year) + (1 | location),
               data = model_data,family = gaussian(), method = "ML")

# Model estimates
summary(model_shannon, details = TRUE)

# Joint test of the three environmental predictors
set.seed(123)
test_shannon <- spaMM::LRT(model_shannon, model_shannon_null, boot.repl = 1000, seed = 123)
test_shannon

# 95% confidence intervals for environmental effects
ci_fixed_shannon <- confint(model_shannon, parm = c("(Intercept)", "esix_500_z", "popden_500_z", "green_spaces_prop_500_z", "log_n_prey"), level = 0.95)
print(ci_fixed_shannon)

# extract 95% confint for variances
extract_variances <- function(fit) {
  lambda <- spaMM::get_ranPars(fit)$lambda
  c(year = unname(lambda[1]), location = unname(lambda[2]))}

# Diversity model
ci_variance_shannon <- confint(model_shannon, parm = extract_variances, level = 0.95, boot_args = list(nsim = 1000, seed = 123))

# 95% percentile bootstrap intervals
attr(ci_variance_shannon, "table")$percent

# Residual diagnostics
sim_model_shannon <- DHARMa::simulateResiduals(fittedModel = model_shannon,refit = TRUE, n = 1000, seed = 123)
plot(sim_model_shannon)

DHARMa::plotResiduals(sim_model_shannon, form = model_data$log_n_prey)
DHARMa::testUniformity(sim_model_shannon)
DHARMa::testDispersion(sim_model_shannon)
set.seed(123)
DHARMa::testOutliers(sim_model_shannon)
DHARMa::testQuantiles(sim_model_shannon)

# figure S7 prey diversity  and sample size ---------------------------------------------------------------------------------------------------------------

figure_S7 <- ggplot(model_data, aes(n_prey_for_diversity, shannon)) +
  geom_point(size = 2, alpha = 0.7) +
  scale_x_log10() +
  labs(x = "Number of prey items (log scale)", y = "Shannon diversity (H) of prey categories") +
  theme_classic()


print(figure_S7)

# sensitivity analysis for prey diversity(500m, 1000m, 2000m) ---------------------------------------------------------------------------------------------

radii <- c(500, 1000, 2000)

environment_vars <- c(paste0("esix_", radii), paste0("popden_", radii), paste0("green_spaces_prop_", radii))

# Standardise predictors separately at each radius
diversity_scale_data <-model_data |>mutate(across(all_of(environment_vars), ~ as.numeric(scale(.x)), .names = "{.col}_z"))

# Reuse the primary model
diversity_scale_models <- list("500" = model_shannon)

# Fit the two additional scales
set.seed(123)
for (radius in c(1000, 2000)) {
  
  model_formula <- as.formula(paste0(
    "shannon ~ ",
    "esix_", radius, "_z + ",
    "popden_", radius, "_z + ",
    "green_spaces_prop_", radius, "_z + ",
    "log_n_prey + (1 | year) + (1 | location)"))
  
  diversity_scale_models[[as.character(radius)]] <-
    spaMM::fitme(model_formula, data = diversity_scale_data, family = gaussian(), method = "ML", seed = 123)
}

# Table S8: Environmental coefficients and 95% confidence intervals ---------------------------------------------------------------------

set.seed(123)
diversity_scale_effects <-
  purrr::imap_dfr(diversity_scale_models, function(model, radius) {
    
    purrr::map_dfr(
      c("esix", "popden", "green_spaces_prop"),
      function(predictor) {
        
        term <- paste0(predictor, "_", radius, "_z")
        ci <- confint(model, parm = term, level = 0.95)$interval
        
        tibble::tibble(
          radius_m = as.numeric(radius),
          predictor = predictor,
          estimate = unname(spaMM::fixef(model)[term]),
          ci_lower = unname(ci[1]),
          ci_upper = unname(ci[2]))})})

print(diversity_scale_effects, n = Inf, width = Inf)

# Supplementary table S9 AICs across buffer radii --------------------------------------------------------------------------------------------------

# Marginal AIC comparison
diversity_scale_fit <-
  purrr::imap_dfr(diversity_scale_models, function(model, radius) {
    
    tibble::tibble(radius_m = as.numeric(radius), AIC = as.numeric(AIC(model))[1])}) |>
  mutate(delta_AIC = AIC - min(AIC))

diversity_scale_fit

# Supplementary Table S10: age analysis for diversity model -------------------------------------------------------------------------------------------

#test whether mean nestling age has an influence on model coefficients
# Mean age per nest-year for items included in diversity
diversity_age_data <-
  prey_table |>
  filter(!is.na(prey_category)) |>
  summarise(
    mean_age = mean(age, na.rm = TRUE),
    .by = location_id)

model_data_age <-
  model_data |>
  left_join(diversity_age_data, by = "location_id", relationship = "one-to-one") |>
  mutate(mean_age_z = as.numeric(scale(mean_age)))


# Add age while retaining all existing model terms
model_shannon_age <- update(model_shannon, . ~ . + mean_age_z, data = model_data_age)

summary(model_shannon_age, details = TRUE)

# Age coefficient and 95% CI
confint(model_shannon_age, parm = "mean_age_z", level = 0.95)

# Compare environmental coefficients and CIs between models
diversity_age_comparison <-
  purrr::imap_dfr(
    list(main = model_shannon, with_age = model_shannon_age),
    function(fit, model_name) {
      
      coefficients <- spaMM::fixef(fit)
      
      purrr::map_dfr(
        names(coefficients),
        function(term) {
          
          estimate <- unname(coefficients[term])
          ci <- confint(fit, parm = term, level = 0.95)$interval
          
          tibble::tibble(
            term = term,
            model_name = model_name,
            result = sprintf(
              "%.3f (%.3f to %.3f)",
              estimate, unname(ci[1]), unname(ci[2])))})}) |>
  tidyr::pivot_wider(names_from = model_name, values_from = result, values_fill = "—") |>
  mutate(term = factor(term,
      levels = c("(Intercept)", "esix_500_z", "popden_500_z",
        "green_spaces_prop_500_z", "log_n_prey", "mean_age_z"),
      labels = c("Intercept", "ESIx", "Human population density",
        "Public green-space cover", "Log number of prey items",
        "Mean age"))) |>
  arrange(term) |>
  rename(`Fixed effect` = term,
         `Main model: estimate (95% CI)` = main,
         `With mean age: estimate (95% CI)` = with_age)
    

# Table S10

print(diversity_age_comparison, n = Inf, width = Inf)

# 3) Proportion of recorded items comprising Brown Rats --------------------------------------------------------------------------------------------

rat_model_data <-
  prey_table |>
  filter(!species %in% "Unidentified") |>
  mutate(rat_binary = if_else(species == "Brown_Rat", 1L, 0L))

# Check for missing prey identities before aggregation
sum(is.na(rat_model_data$rat_binary))

# Aggregate to one row per nest-year
rat_model_data <-
  rat_model_data |>
  group_by(location_id) |>
  summarise(location = first(location),
           year = first(year),
           n_rats = sum(rat_binary == 1L),
           n_nonrats = sum(rat_binary == 0L),
           n_items = n(),
           prop_rats = n_rats / n_items,
           across(c(esix_500, popden_500, green_spaces_prop_500,
                    esix_1000, popden_1000, green_spaces_prop_1000,
                    esix_2000, popden_2000, green_spaces_prop_2000), first), .groups = "drop") |>
  filter(if_all(c(location, year, esix_500, popden_500, green_spaces_prop_500,
                                  esix_1000, popden_1000, green_spaces_prop_1000,
                                  esix_2000, popden_2000, green_spaces_prop_2000), ~ !is.na(.x))) |>
  mutate(location = factor(location),
         year = factor(year), across(c(esix_500, popden_500, green_spaces_prop_500,
                                       esix_1000, popden_1000, green_spaces_prop_1000,
                                       esix_2000, popden_2000, green_spaces_prop_2000),
      ~ as.numeric(scale(.x)), .names = "{.col}_z"))


# Summarise the sample entering the model
rat_model_data |>
  summarise(
    n_nest_years = n(),
    n_locations = n_distinct(location),
    n_years = n_distinct(year),
    total_items = sum(n_items),
    total_rats = sum(n_rats),
    total_nonrats = sum(n_nonrats),
    min_items_per_nest_year = min(n_items),
    max_items_per_nest_year = max(n_items))


# test collinearity with Pearson correlation
corrplot.mixed(cor(rat_model_data |> dplyr::select(popden_500, esix_500,green_spaces_prop_500,
                                               popden_1000, esix_1000,green_spaces_prop_1000,
                                               popden_2000, esix_2000,green_spaces_prop_2000),
                   method = "pearson"), tl.pos = "lt", tl.cex = 1, number.cex = 0.8, addCoefasPercent = FALSE)

# main model: Rat versus non-rat counts for each nest-year
set.seed(123)
model_rat <- 
  spaMM::fitme(cbind(n_rats, n_nonrats) ~ esix_500_z + popden_500_z + green_spaces_prop_500_z + (1 | year) + (1 | location),
               data = rat_model_data, family = binomial(link = "logit"), method = "ML")

summary(model_rat, details = TRUE)

sim_model_rat <- DHARMa::simulateResiduals(fittedModel = model_rat, n = 1000, refit = FALSE, seed = 123)
plot(sim_model_rat)

DHARMa::testUniformity(sim_model_rat)
DHARMa::testDispersion(sim_model_rat)
set.seed(123)
DHARMa::testOutliers(sim_model_rat)

# Check residual patterns against the number of included items
DHARMa::plotResiduals(sim_model_rat, form = rat_model_data$n_items)

# Reduced model without environmental predictors
model_rat_null <- update(model_rat, . ~ . - esix_500_z - popden_500_z - green_spaces_prop_500_z)

ci_intercept_rat <- confint(model_rat, parm = "(Intercept)", level = 0.95)
print(ci_intercept_rat)

# 95% confint of variances in Rat model
ci_variance_rat <- confint(model_rat, parm = extract_variances, level = 0.95, boot_args = list(nsim = 1000, seed = 123))

# 95% percentile bootstrap intervals
attr(ci_variance_rat, "table")$percent

# Joint contribution of the three environmental predictors
set.seed(123)
test_rat <- spaMM::LRT(model_rat, model_rat_null, boot.repl = 1000, seed = 123)
test_rat

# test contribution of ESIx -------------------------------------------------------------
model_rat_no_esix <- update(model_rat,. ~ . - esix_500_z)

set.seed(123)
test_rat_esix <- spaMM::LRT(model_rat, model_rat_no_esix, boot.repl = 1000, seed = 123)
test_rat_esix


exp(-spaMM::fixef(model_rat)["esix_500_z"]) # Odds ratio for a one-SD decrease
exp(-rev(confint(model_rat, parm = "esix_500_z", level = 0.95)$interval)) # 95% CI: lower, upper

# test contribution of human population density ----------------------------------------
model_rat_no_popden <- update(model_rat,. ~ . - popden_500_z)

set.seed(123)
test_rat_popden <- spaMM::LRT(model_rat, model_rat_no_popden, boot.repl = 1000, seed = 123)
test_rat_popden

# Confidence interval for the human population density coefficient
confint(model_rat, parm = "popden_500_z", level = 0.95)

# test contribution of urban green-space cover -----------------------------------------
model_rat_no_greenspace <- update(model_rat,. ~ . - green_spaces_prop_500_z)

set.seed(123)
test_rat_greenspace <- spaMM::LRT(model_rat, model_rat_no_greenspace, boot.repl = 1000, seed = 123)
test_rat_greenspace

# Confidence interval for the human population density coefficient
confint(model_rat, parm = "green_spaces_prop_500_z", level = 0.95)

#######################################################################################################################

## sensitivity analysis
## we compare 3 models, one for each radius, to see whether buffer size has an impact on model outcome

# Sensitivity analysis: 500, 1000 and 2000 m -------------------------------

# Reuse the primary model
rat_scale_models <- list("500" = model_rat)

# Fit models at the two additional radii
for (radius in c(1000, 2000)) {
  
  model_formula <- as.formula(paste0(
    "cbind(n_rats, n_nonrats) ~ ",
    "esix_", radius, "_z + ",
    "popden_", radius, "_z + ",
    "green_spaces_prop_", radius, "_z + ",
    "(1 | year) + (1 | location)"))
  set.seed(123)
  rat_scale_models[[as.character(radius)]] <-
    spaMM::fitme(
      model_formula,
      data = rat_model_data,
      family = binomial(link = "logit"),
      method = "ML")}

# Environmental coefficients, 95% CIs and odds ratios
rat_scale_effects <-
  purrr::imap_dfr(rat_scale_models, function(model, radius) {
    
    purrr::map_dfr(
      c("esix", "popden", "green_spaces_prop"),
      function(predictor) {
        
        term <- paste0(predictor, "_", radius, "_z")
        ci <- confint(model, parm = term, level = 0.95)$interval
        
        tibble::tibble(
          radius_m = as.numeric(radius),
          predictor = predictor,
          estimate = unname(spaMM::fixef(model)[term]),
          ci_lower = unname(ci[1]),
          ci_upper = unname(ci[2]))})}) |>
  mutate(odds_ratio = exp(estimate),
    or_lower = exp(ci_lower),
    or_upper = exp(ci_upper))

# Table S13 Sensitivity analysis rat model ---------------------------------
print(rat_scale_effects, n = Inf, width = Inf)

# Marginal AIC comparison
rat_scale_fit <-
  purrr::imap_dfr(rat_scale_models, function(model, radius) {
    
    tibble::tibble(
      radius_m = as.numeric(radius),
      AIC = as.numeric(AIC(model))[1])}) |>
  mutate(delta_AIC = AIC - min(AIC))

# Table S14 AIC comparison: Sensitivity analysis rat model --------------------------------------------------------------------------------------

rat_scale_fit

# Residual diagnostics for the additional models
for (radius in c("1000", "2000")) {
  
  cat("\nBuffer radius:", radius, "m\n")
  
  sim <- DHARMa::simulateResiduals(
    fittedModel = rat_scale_models[[radius]],
    n = 1000,
    refit = FALSE,
    seed = 123
  )
  
  plot(sim)
  print(DHARMa::testUniformity(sim))
  print(DHARMa::testDispersion(sim))
  set.seed(123)
  print(DHARMa::testOutliers(sim))
}


# Prediction grid across the observed ESIx range
pred_rats <-
  tibble::tibble(esix_500_z = seq(min(rat_model_data$esix_500_z), max(rat_model_data$esix_500_z), length.out = 200),
    popden_500_z = 0, green_spaces_prop_500_z = 0)

# Fixed-effect predictions and uncertainty on the logit scale
X <- model.matrix( ~ esix_500_z + popden_500_z + green_spaces_prop_500_z, data = pred_rats)

beta <- spaMM::fixef(model_rat)
V <- as.matrix(vcov(model_rat))

X <- X[, names(beta), drop = FALSE]
V <- V[names(beta), names(beta), drop = FALSE]

pred_rats <-
  pred_rats |>
  mutate(
    eta = as.vector(X %*% beta),
    se = sqrt(rowSums((X %*% V) * X)),
    probability = plogis(eta),
    lower = plogis(eta - qnorm(0.975) * se),
    upper = plogis(eta + qnorm(0.975) * se))

# Figure
figure_2 <-
  ggplot(pred_rats, aes(esix_500_z, probability)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "#007F82") +
  geom_point(data = rat_model_data, aes(x = esix_500_z, y = prop_rats, size = n_items),
    inherit.aes = FALSE, colour = "grey35", alpha = 0.4) +
  geom_line(colour = "#007F82", linewidth = 1.2) +
  geom_rug(data = rat_model_data, aes(x = esix_500_z), inherit.aes = FALSE, sides = "b", alpha = 0.4) +
scale_size_continuous(name = "Number of \nprey items", range = c(2, 6)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "Standardised ESIx",
       y = "Proportion of Brown rats") +
  theme_classic() +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.15),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 12),
    legend.position = "right",
    plot.margin = margin(10, 15, 10, 10))

figure_2 #6x9

# table S15 sensitivity analysis: effect of age
# test whether mean age of young during observation period has an effect on the rat model -------------------------------------------

# Mean age of young at recorded rat and non-rat items
rat_age_data <-
  prey_table |>
  filter(!species %in% "Unidentified") |>
  summarise(mean_age = mean(age, na.rm = TRUE), .by = location_id)

rat_model_data_age <-
  rat_model_data |>
  left_join(rat_age_data, by = "location_id", relationship = "one-to-one") |>
  mutate(mean_age_z = as.numeric(scale(mean_age)))

# Ensure that the sensitivity model uses the same nest-years
stopifnot(all(is.finite(rat_model_data_age$mean_age_z)))

# Add age; retain all other predictors and random effects
model_rat_age <- update(model_rat, . ~ . + mean_age_z, data = rat_model_data_age)

summary(model_rat_age, details = TRUE)

# Compare fixed-effect estimates and 95% CIs
rat_age_comparison <-
  purrr::imap_dfr(
    list(main = model_rat, with_age = model_rat_age),
    function(fit, model_name) {
      coefficients <- spaMM::fixef(fit)
      purrr::map_dfr(names(coefficients),
        function(term) {
          estimate <- unname(coefficients[term])
          ci <- confint(fit, parm = term, level = 0.95)$interval
          
          tibble::tibble(term = term, model_name = model_name, result = sprintf("%.3f (%.3f to %.3f)",
              estimate, unname(ci[1]), unname(ci[2])))})}) |>
  tidyr::pivot_wider(names_from = model_name, values_from = result, values_fill = "—") |>
  mutate(term = factor(term, levels = c("(Intercept)", "esix_500_z", "popden_500_z", "green_spaces_prop_500_z", "mean_age_z"),
      labels = c("Intercept", "ESIx", "Human population density", "Public green-space cover", "Mean age"))) |>
  arrange(term) |>
  rename(`Fixed effect` = term,
    `Main model: estimate (95% CI)` = main,
    `With mean age: estimate (95% CI)` = with_age)

print(rat_age_comparison, n = Inf, width = Inf)

# 4) Diel prey-delivery patterns ------------------------------------------------------------------------------------------------

## restructure data as counts of prey deliveries per nest-hour
# Reproduce the verified grid-completion rule.
# Zero counts assume coverage within the retained date span.
  prey_table |>
  mutate(date = as.Date(datetime, tz = "Europe/Berlin"),
         hour = lubridate::hour(datetime)) |>
  count(location_id, location, year, date, hour, name = "deliveries") |>
  group_by(location_id, location, year) |>
  tidyr::complete(
    date = seq.Date(min(date), max(date), by = "day"),
    hour = 4:21, fill = list(deliveries = 0L)) |>
  filter(date > min(date), date < max(date), hour %in% 4:21) |>
  ungroup() |>
  left_join(prey_table |>
      filter(!is.na(age), !is.na(datetime)) |>
      summarise(reference_date = first(as.Date(datetime, tz = "Europe/Berlin")),
                reference_age = first(age), .by = location_id),by = "location_id", relationship = "many-to-one") |>
  mutate(age = reference_age + as.numeric(date - reference_date),
    across(c(location_id, location, year), factor),
    weekend = factor(
      if_else(lubridate::wday(date, week_start = 1) >= 6, "weekend", "weekday"),levels = c("weekday", "weekend"))) |>
  select(-reference_date, -reference_age) |>
  arrange(location_id, date, hour)


## modelling overall prey delivery -------------------------------------------------------------------------------------

## Overall recorded prey deliveries per monitored nest-hour
## Fit six candidate models using ML and compare AIC
## Refit the selected model using REML for estimates, diagnostics and predictions
## All models include daily age and location/year random intercepts
## Nest-year variation is represented by an intercept or factor smooth

# m_activity_no_diel: no time-of-day effect; nest-year random intercept
m_activity_no_diel <-
  gam(deliveries ~ age +
      s(location_id, bs = "re") +
      s(location, bs = "re") +
      s(year, bs = "re"),
    family = nb(), data = activity_model_data, method = "ML")

# m_activity_null: nest-year diel smooths, without an explicit shared diel curve
m_activity_null <-
  gam(deliveries ~ age +
        s(hour, location_id, bs = "fs", k = 5) +
        s(location, bs = "re") + s(year, bs = "re"),
      family = nb(), data = activity_model_data, method = "ML")

# Shared diel curve
m_activity_diel <-
  gam(deliveries ~ age + s(hour, bs = "tp", k = 18) +
        s(hour, location_id, bs = "fs", k = 5) +
        s(location, bs = "re") + s(year, bs = "re"),
      family = nb(), data = activity_model_data, method = "ML")

# Weekend effect without a shared diel curve
m_activity_weekend <-
  gam(deliveries ~ age + weekend +
        s(hour, location_id, bs = "fs", k = 5) +
        s(location, bs = "re") + s(year, bs = "re"),
      family = nb(), data = activity_model_data, method = "ML")

# Shared diel curve plus weekend effect
m_activity_additive <-
  gam(deliveries ~ age + weekend + s(hour, bs = "tp", k = 18) +
        s(hour, location_id, bs = "fs", k = 5) +
        s(location, bs = "re") + s(year, bs = "re"),
      family = nb(), data = activity_model_data, method = "ML")

# Separate weekday and weekend curves
m_activity_interaction <-
  gam(deliveries ~ age + weekend +
        s(hour, by = weekend, bs = "tp", k = 18) +
        s(hour, location_id, bs = "fs", k = 5) +
        s(location, bs = "re") + s(year, bs = "re"),
      family = nb(), data = activity_model_data, method = "ML")

# Compare all six models
activity_models <- list(
  no_diel = m_activity_no_diel,
  nestyear_smooths_only = m_activity_null,
  diel = m_activity_diel,
  weekend = m_activity_weekend,
  additive = m_activity_additive,
  interaction = m_activity_interaction)

activity_AIC <-
  AIC(m_activity_no_diel, m_activity_null, m_activity_diel,
      m_activity_weekend, m_activity_additive, m_activity_interaction) |>
  tibble::as_tibble() |>
  mutate(model = names(activity_models), delta_AIC = AIC - min(AIC)) |>
  select(model, df, AIC, delta_AIC) |>
  arrange(AIC)

activity_AIC

best_model_activity <- activity_models[[activity_AIC$model[1]]]
final_model_activity <- update(best_model_activity, method = "REML")

summary(final_model_activity)

set.seed(123)
gam.check(final_model_activity)

# Simulation-based residual diagnostics
sim_activity <- DHARMa::simulateResiduals(fittedModel = final_model_activity, n = 1000, refit = FALSE, seed = 123)

plot(sim_activity)

set.seed(123)
DHARMa::testUniformity(sim_activity)
DHARMa::testDispersion(sim_activity)
DHARMa::testZeroInflation(sim_activity)
DHARMa::testOutliers(sim_activity, type = "bootstrap", nBoot = 1000, plot = FALSE)

# Residual patterns
DHARMa::plotResiduals(sim_activity, form = activity_model_data$age)
DHARMa::plotResiduals(sim_activity, form = activity_model_data$hour)

stopifnot(nobs(final_model_activity) == nrow(activity_model_data))

hour_pairs <-
  activity_model_data |>
  mutate(row_id = row_number()) |>
  arrange(location_id, date, hour) |>
  group_by(location_id, date) |>
  mutate(previous_row = lag(row_id),
         previous_hour = lag(hour)) |>
  ungroup() |> filter(hour - previous_hour == 1)

mu_activity <- fitted(final_model_activity)
theta_activity <- final_model_activity$family$getTheta(TRUE)
sd_activity <- sqrt(mu_activity + mu_activity^2 / theta_activity)

lag1_activity <- function(y) {
  r <- (y - mu_activity) / sd_activity
  cor(r[hour_pairs$previous_row], r[hour_pairs$row_id])
}

# Observed correlation
lag1_activity(activity_model_data$deliveries)

# Compare with correlations expected under the fitted model
DHARMa::testGeneric(sim_activity, summary = lag1_activity, alternative = "two.sided", methodName = "Within-nest-day lag-1 Pearson residual correlation")


set.seed(123)

beta <- coef(final_model_activity)
draws <- MASS::mvrnorm(1000, beta, vcov(final_model_activity, unconditional = TRUE))
grid <- tibble(hour = seq(4, 21, length.out = 200))

nest_days <- activity_model_data |>
  distinct(location_id, location, year, date, age) |>
  split(~ location_id, drop = TRUE)

nest_predictions <- list()
simulated_means <- matrix(0, nrow(grid), nrow(draws))

for (id in names(nest_days)) {
  d <- nest_days[[id]]
  ages <- d$age - mean(d$age)
  
  nd <- d |> distinct(location_id, location, year) |>
    tidyr::crossing(grid) |> mutate(age = mean(d$age))
  
  X <- predict(final_model_activity, nd, type = "lpmatrix")
  
  nest_predictions[[id]] <- nd |>
    transmute(location_id, hour = hour + 0.5,
              fit = exp(as.numeric(X %*% beta)) * mean(exp(ages * beta["age"])))
  
  simulated_means <- simulated_means +
    sweep(exp(X %*% t(draws)), 2,
          colMeans(exp(outer(ages, draws[, "age"]))), "*") / length(nest_days)
}

pred_activity_nests <- bind_rows(nest_predictions)
ci <- t(apply(simulated_means, 1, quantile, probs = c(0.025, 0.975)))

pred_activity <- pred_activity_nests |>
  summarise(fit = mean(fit), .by = hour) |> arrange(hour) |>
  mutate(lower = ci[, 1], upper = ci[, 2])

figure_2a <-
  ggplot(pred_activity, aes(hour, fit)) +
  #geom_line(data = pred_activity_nests, aes(group = location_id),
  #          colour = "grey50", alpha = 0.3, linewidth = 0.3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18, fill = "seagreen4") +
  geom_line(colour = "seagreen4", linewidth = 1.2) +
  labs(x = "Time of day (CEST)", y = "Predicted prey items\nper nest-hour") +
  scale_x_continuous(limits = c(4, 22), breaks = seq(4, 22, 2),
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, NA)) +
  theme_classic() +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.15),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 12),
        plot.margin = margin(10, 15, 10, 10))

figure_2a

# Diel patterns for individual prey groups --------------------------------------------------------------------------
  
## create separate dataframe for focal species
# Assign prey categories

# Assign the six focal prey categories
diel_categories <- c("bird", "Brown_Rat", "Eurasian_Rabbit", "Long_tailed_mice", "voles", "mole")

diel_model_data <-
  prey_table |>
  filter(!species %in% c("Unidentified", "Unidentified_mice"),
         !species_group %in% c("Unidentified", "Unidentified_mice")) |>
  mutate(bird = as.integer(class == "bird"),
         Brown_Rat = as.integer(species == "Brown_Rat"),
         Eurasian_Rabbit = as.integer(species == "Eurasian_Rabbit"),
         Long_tailed_mice = as.integer(species_group == "Long-tailed_mice"),
         voles = as.integer(species_group == "Voles"),
         mole = as.integer(species == "European_Mole")) |>
  filter(if_any(all_of(diel_categories), ~ .x == 1L)) |>
  droplevels()


# Counts per nest-hour using the overall model's monitored hours
diel_hourly_data <-
  activity_model_data |>
  select(location_id, location, year, date, hour, age, weekend) |>
  left_join(diel_model_data |>
      mutate(date = as.Date(datetime, tz = "Europe/Berlin"), hour = lubridate::hour(datetime)) |>
      summarise(across(all_of(diel_categories), sum),
        .by = c(location_id, date, hour) ), by = c("location_id", "date", "hour"), relationship = "one-to-one") |>
  mutate(across(all_of(diel_categories), ~ coalesce(.x, 0L)),
         across(c(location_id, location, year, weekend), factor)) |>
    pivot_longer(all_of(diel_categories), names_to = "category", values_to = "deliveries") |>
  arrange(category, location_id, date, hour)

# Sample sizes entering the models
diel_hourly_data |>
  summarise(n_items = sum(deliveries), n_nest_hours = n(), n_nest_years = n_distinct(location_id), .by = category)

# Figure S16: observed rates from the filtered hourly dataset ---------------------------------------------------------

# Observed hourly rates and sample sizes
diel_hourly_rates <-
  diel_hourly_data |>
  summarise(n_items = sum(deliveries), rate = n_items / n(), .by = c(category, hour)) |>
  mutate(category = factor(category,
    levels = c("Brown_Rat", "Eurasian_Rabbit", "Long_tailed_mice",
               "voles", "mole", "bird"),
    labels = c("Brown rat", "European rabbit", "Long-tailed mice",
               "Voles", "European mole", "Birds")))

facet_labels <- diel_hourly_rates |>
  summarise(n_items = sum(n_items), .by = category) |>
  transmute(
    category = as.character(category),
    label = paste0(category, " (n = ", n_items, ")")) |>
  tibble::deframe()

# Figure S16
figure_S16 <-
  ggplot(diel_hourly_rates, aes(hour + 0.5, rate, fill = category)) +
  geom_col(width = 1, alpha = 0.7, colour = "grey35", linewidth = 0.2) +
  facet_wrap(~ category, ncol = 3, scales = "free_y", axes = "all_x", labeller = as_labeller(facet_labels)) +
  labs(x = "Time of day (CEST)", y = "Recorded prey items per monitored nest-hour") +
  scale_x_continuous(
    limits = c(4, 22), breaks = seq(4, 22, 2),
    expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c(
    "Brown rat" = "#D55E00", "European rabbit" = "#E69F00",
    "Long-tailed mice" = "#009E73", "Voles" = "#56B4E9",
    "European mole" = "#CC79A7", "Birds" = "#0072B2")) +
  theme_classic() +
  theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.15),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 12),
        plot.margin = margin(10, 15, 10, 10),
        legend.position = "none")
    
figure_S16
    
# model building of diel models --------------------------------------------------------------------------------------

# Six candidate models
re <- 's(location, bs="re") + s(year, bs="re")'
fs <- 's(hour, location_id, bs="fs", k=5)'
hs <- 's(hour, bs="tp", k=18)'

formulas <- list(
  no_diel = paste('age + s(location_id, bs="re") +', re),
  nestyear_smooths_only = paste("age +", fs, "+", re),
  diel = paste("age +", hs, "+", fs, "+", re),
  weekend = paste("age + weekend +", fs, "+", re),
  additive = paste("age + weekend +", hs, "+", fs, "+", re),
  interaction = paste(
    'age + weekend + s(hour, by=weekend, bs="tp", k=18) +', fs, "+", re)
) |> map(~ as.formula(paste("deliveries ~", .x)))

categories <- unique(diel_hourly_data$category)
diel_results <- list()
started <- Sys.time()

for (i in seq_along(categories)) {
  
  category_i <- categories[i]
  d <- diel_hourly_data |>
    filter(category == category_i) |>
    mutate(across(c(location_id, location, year, weekend), factor)) |>
    droplevels() |>
    arrange(location_id, date, hour)
  
  cat(sprintf("\n[%d/%d] %s: fitting six models\n",
              i, length(categories), category_i))
  flush.console()
  
  models <- imap(formulas, function(f, name) {
    cat("  ", name, "\n")
    flush.console()
    gam(f, family = nb(), data = d, method = "ML")
  })
  
  comparison <- imap_dfr(models, ~ tibble(
    model = .y,
    df = as.numeric(attr(logLik(.x), "df")),
    AIC = AIC(.x)
  )) |>
    mutate(delta_AIC = AIC - min(AIC)) |>
    arrange(AIC)
  
  selected <- comparison$model[1]
  final <- gam(
    formula(models[[selected]]),
    family = nb(), data = d, method = "REML"
  )
  stopifnot(nobs(final) == nrow(d))
  
  cat("  Selected:", selected, "— checking diagnostics\n")
  flush.console()
  
  set.seed(123)
  kc <- mgcv::k.check(final)
  sm <- summary(final)
  
  sim <- DHARMa::simulateResiduals(
    final, n = 1000, refit = FALSE, seed = 123
  )
  
  uniformity <- DHARMa::testUniformity(sim, plot = FALSE)
  dispersion <- DHARMa::testDispersion(sim, plot = FALSE)
  zeros <- DHARMa::testZeroInflation(sim, plot = FALSE)
  
  set.seed(123)
  outliers <- DHARMa::testOutliers(
    sim, type = "bootstrap", nBoot = 1000, plot = FALSE
  )
  
  # Consecutive hours within nest-days
  pairs <- d |>
    mutate(row = row_number()) |>
    group_by(location_id, date) |>
    mutate(previous = lag(row), previous_hour = lag(hour)) |>
    ungroup() |>
    filter(hour - previous_hour == 1)
  
  mu <- fitted(final)
  sd_res <- sqrt(mu + mu^2 / final$family$getTheta(TRUE))
  
  lag1 <- function(y) {
    r <- (y - mu) / sd_res
    cor(r[pairs$previous], r[pairs$row])
  }
  
  temporal <- DHARMa::testGeneric(
    sim, summary = lag1, alternative = "two.sided", plot = FALSE
  )
  
  diagnostics <- tibble(
    category = category_i, selected_model = selected,
    n_items = sum(d$deliveries), n_hours = nrow(d),
    converged = final$converged,
    deviance_explained_pct = 100 * sm$dev.expl,
    uniformity_p = uniformity$p.value,
    dispersion_ratio = unname(dispersion$statistic),
    dispersion_p = dispersion$p.value,
    zero_ratio = unname(zeros$statistic),
    zero_p = zeros$p.value,
    outlier_p = outliers$p.value,
    lag1_r = lag1(d$deliveries), lag1_p = temporal$p.value
  )
  
  # Age coefficient and approximate 95% Wald intervals
  b <- unname(coef(final)["age"])
  se <- sqrt(vcov(final, unconditional = TRUE)["age", "age"])
  
  age_effect <- tibble(
    category = category_i, estimate = b, SE = se,
    lower = b - 1.96 * se, upper = b + 1.96 * se,
    rate_ratio = exp(b),
    rr_lower = exp(lower), rr_upper = exp(upper)
  )
  
  diel_results[[category_i]] <- list(
    models = models, final = final, AIC = comparison,
    diagnostics = diagnostics, residuals = sim,
    basis_check = as.data.frame(kc) |>
      rownames_to_column("term") |> as_tibble(),
    age_effect = age_effect
  )
  
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  cat(sprintf(
    "  Elapsed: %.1f min | Estimated remaining: %.1f min\n",
    elapsed, elapsed / i * (length(categories) - i)
  ))
  flush.console()
}

# Combined tables and selected models
diel_AIC <- imap_dfr(diel_results, ~ mutate(.x$AIC, category = .y))
diel_diagnostics <- map_dfr(diel_results, "diagnostics")
diel_basis_checks <- imap_dfr(
  diel_results, ~ mutate(.x$basis_check, category = .y)
)
diel_age_effects <- map_dfr(diel_results, "age_effect")
diel_final_models <- map(diel_results, "final")

print(diel_diagnostics, n = Inf, width = Inf)
diel_basis_checks |> tibble::as_tibble() |> print(n = Inf, width = Inf)
print(diel_age_effects, n = Inf, width = Inf)



# Creating supplementary tables for model support --------------------------------------------------------------------------

# Combine overall and prey-group results
all_results <- c(
  list(Overall = list(
    models = activity_models,
    final = final_model_activity,
    AIC = activity_AIC)), diel_results)

response_labels <- c(
  Overall = "Overall",
  Brown_Rat = "Brown rat",
  Eurasian_Rabbit = "European rabbit",
  Long_tailed_mice = "Long-tailed mice",
  voles = "Voles",
  mole = "European mole",
  bird = "Birds")

label_response <- function(x) {
  factor(unname(response_labels[as.character(x)]), levels = unname(response_labels))}

# Table S17 comparison of all candidate models ------------------------------------------------------------------------

table_S17 <- imap_dfr(all_results, function(result, response_i) {
  
  rows <- imap_dfr(result$models, function(m, model_i) {
    ll <- logLik(m)
    
    tibble( response = response_i,
            model = model_i,
            n_hours = nobs(m),
            K_eff = as.numeric(attr(ll, "df")),
            logLik = as.numeric(ll),
            AIC = AIC(m))})
  
  stopifnot(n_distinct(rows$n_hours) == 1L)
  
  rows |>mutate(
      delta_AIC = AIC - min(AIC),
      weight = exp(-0.5 * delta_AIC) /
        sum(exp(-0.5 * delta_AIC)),
      selected = model == result$AIC$model[1])}) |>
  mutate(response = label_response(response)) |>
  arrange(response, AIC) |>
  mutate(across(c(K_eff, logLik, AIC, delta_AIC),~ sprintf("%.1f", .x)),
    weight = if_else(weight < 0.001, "<0.001", sprintf("%.3f", weight))) |>
  print(n = Inf, width = Inf)

table_S17 |> print(n =100)

# Table S18: compact selected-model summary ------------------------------------

fmt_p18 <- function(p) {
  if (is.na(p)) return("—")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

smooth_cell18 <- function(st, term) {
  i <- match(term, gsub("[[:space:]]+", "", rownames(st)))
  if (is.na(i)) return("—")
  
  paste0(
    sprintf("%.1f", st[i, 1]),
    " (", fmt_p18(st[i, 4]), ")"
  )
}

table_S18 <- imap_dfr(all_results, function(result, response_i) {
  m <- result$final
  sm <- summary(m)
  mf <- model.frame(m)
  
  b <- unname(coef(m)["age"])
  se <- sqrt(vcov(m, unconditional = TRUE)["age", "age"])
  
  tibble(
    Response = response_i,
    `Prey items` = sum(model.response(mf)),
    theta = sprintf("%.3f", m$family$getTheta(TRUE)),
    `Deviance (%)` = sprintf("%.1f", 100 * sm$dev.expl),
    
    `Age RR (95% CI)` = sprintf(
      "%.3f (%.3f–%.3f)",
      exp(b),
      exp(b - qnorm(0.975) * se),
      exp(b + qnorm(0.975) * se)
    ),
    
    `Shared smooth EDF (P)` =
      smooth_cell18(sm$s.table, "s(hour)"),
    
    `Nest-year smooth EDF (P)` =
      smooth_cell18(sm$s.table, "s(hour,location_id)")
  )
}) |>
  mutate(Response = label_response(Response)) |>
  arrange(Response) |>
  mutate(Response = as.character(Response)) |>
  print(n = Inf, width = Inf)

table_S18



# Table S19: diagnostic table ---------------------------------------------------

set.seed(123)

ot <- list(
  uniformity = DHARMa::testUniformity(sim_activity, plot = FALSE),
  dispersion = DHARMa::testDispersion(sim_activity, plot = FALSE),
  zeros = DHARMa::testZeroInflation(sim_activity, plot = FALSE),
  outliers = DHARMa::testOutliers(sim_activity, type = "bootstrap", nBoot = 1000, plot = FALSE),
  temporal = DHARMa::testGeneric(
    sim_activity, summary = lag1_activity,
    alternative = "two.sided", plot = FALSE))

diagnostics_S19 <- bind_rows(
  tibble(
    category = "Overall",
    converged = final_model_activity$converged,
    uniformity_p = ot$uniformity$p.value,
    dispersion_ratio = unname(ot$dispersion$statistic),
    dispersion_p = ot$dispersion$p.value,
    zero_ratio = unname(ot$zeros$statistic),
    zero_p = ot$zeros$p.value,
    outlier_p = ot$outliers$p.value,
    lag1_r = lag1_activity(activity_model_data$deliveries),
    lag1_p = ot$temporal$p.value), map_dfr(diel_results, "diagnostics"))

# Basis check for the shared diel smooth
set.seed(123)

overall_k <- mgcv::k.check(final_model_activity) |>
  as.data.frame() |>
  rownames_to_column("term") |>
  mutate(category = "Overall")

basis_S19 <- bind_rows(
  overall_k,
  imap_dfr(diel_results, ~ mutate(.x$basis_check, category = .y))) |>
  filter(term == "s(hour)") |>
  transmute(category, k_index = .data[["k-index"]], k_p = .data[["p-value"]])

# Formatting helpers
fmt_p <- function(p) {
  if_else(
    is.na(p), "—",
    if_else(p < 0.001, "<0.001", sprintf("%.3f", p)))}

stat_p <- function(x, p, digits = 2) {
  if_else(
    is.na(x) | is.na(p), "—",
    paste0(
      sprintf(paste0("%.", digits, "f"), x),
      " (", fmt_p(p), ")"))}

# Generate and print ONE table
table_S19 <- diagnostics_S19 |>
  left_join(basis_S19, by = "category") |>
  mutate(response = label_response(category)) |>
  arrange(response) |>
  transmute(
    Response = as.character(response),
    `Uniformity P` = fmt_p(uniformity_p),
    `Dispersion (P)` = stat_p(dispersion_ratio, dispersion_p),
    `Zeros (P)` = stat_p(zero_ratio, zero_p),
    `Outliers P` = fmt_p(outlier_p),
    `Lag-1 r (P)` = stat_p(lag1_r, lag1_p, digits = 3),
    `k-index (P)` = stat_p(k_index, k_p)) |>
  print(n = Inf, width = Inf)



# Conditional predictions retaining fitted group-specific effects
# Averaged over observed ages within each nest-year,
# followed by equal weighting across nest-years

set.seed(123)
grid <- tibble(hour = seq(4, 21, length.out = 200))

diel_plot_data <- imap(diel_results, function(result, category_i) {
  
  cat("Predicting:", category_i, "\n")
  model <- result$final
  stopifnot(!"weekend" %in% all.vars(formula(model)))
  
  beta <- coef(model)
  draws <- MASS::mvrnorm(
    1000, beta, vcov(model, unconditional = TRUE)
  )
  
  nest_days <- diel_hourly_data |>
    filter(category == category_i) |>
    distinct(location_id, location, year, date, age) |>
    mutate(across(c(location_id, location, year), factor)) |>
    split(~ location_id, drop = TRUE)
  
  curves <- list()
  simulated_means <- matrix(0, nrow(grid), nrow(draws))
  
  for (id in names(nest_days)) {
    d <- nest_days[[id]]
    ages <- d$age - mean(d$age)
    
    nd <- d |> distinct(location_id, location, year) |>
      crossing(grid) |> mutate(age = mean(d$age))
    
    X <- predict(model, nd, type = "lpmatrix")
    
    # Exact age averaging for the fitted additive linear age effect
    curves[[id]] <- nd |>
      transmute(
        category = category_i, location_id, hour = hour + 0.5,
        fit = exp(as.numeric(X %*% beta)) *
          mean(exp(ages * beta["age"]))
      )
    
    simulated_means <- simulated_means +
      sweep(exp(X %*% t(draws)), 2,
            colMeans(exp(outer(ages, draws[, "age"]))), "*") /
      length(nest_days)
  }
  
  curves <- bind_rows(curves)
  ci <- t(apply(simulated_means, 1, quantile, probs = c(0.025, 0.975)))
  
  average <- curves |>
    summarise(fit = mean(fit), .by = c(category, hour)) |>
    arrange(hour) |>
    mutate(lower = ci[, 1], upper = ci[, 2])
  
  list(nests = curves, average = average)
})

# Combine and label both plotting datasets
label_category <- function(d) {
  d |> mutate(category = factor(
    category,
    levels = c("Brown_Rat", "Eurasian_Rabbit", "Long_tailed_mice",
               "voles", "mole", "bird"),
    labels = c("Brown rat", "European rabbit", "Long-tailed mice",
               "Voles", "European mole", "Birds")
  ))
}

diel_predictions <- map_dfr(diel_plot_data, "average") |> label_category()
diel_nest_predictions <- map_dfr(diel_plot_data, "nests") |> label_category()


# Mole prediction and CI from the selected no-diel model
mole_prediction <- diel_predictions |>
  filter(category == "European mole") |>
  summarise(
    predicted_items_per_nest_hour = first(fit),
    lower_95 = first(lower),
    upper_95 = first(upper)
  )

mole_prediction

# Combine overall provisioning and the five remaining prey groups
combined_predictions <- bind_rows(
  pred_activity |> mutate(category = "Overall"),
  diel_predictions |>
    mutate(category = as.character(category)) |>
    filter(category != "European mole")) |>
  mutate(category = factor(category,levels = c("Overall", "Brown rat", "European rabbit",
               "Long-tailed mice", "Voles", "Birds")))

panel_colours <- c(
  "Overall" = "#007F82",
  "Brown rat" = "#5865A3",
  "European rabbit" = "#426A8C",
  "Long-tailed mice" = "#347A5A",
  "Voles" = "#B46A4C",
  "Birds" = "#934C66")

facet_labels <- c(
  "Overall" = "a     Overall",
  "Brown rat" = "b     Brown rat",
  "European rabbit" = "c     European rabbit",
  "Long-tailed mice" = "d     Long-tailed mice",
  "Voles" = "e     Voles",
  "Birds" = "f     Birds")

figure_diel <-
  ggplot(combined_predictions, aes(hour, fit, colour = category, fill = category)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = panel_colours) +
  scale_fill_manual(values = panel_colours) +
  facet_wrap(~ category, ncol = 3, scales = "free_y", axes = "all_x", labeller = as_labeller(facet_labels)) +
  scale_x_continuous(limits = c(4, 22), breaks = seq(4, 22, 4)) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Time of day (CEST)", y = "Predicted prey items per nest-hour") +
  theme_classic() +
  theme(strip.background = element_rect(fill = "grey80", colour = NA, linewidth = .5),
        strip.text = element_text(face = "bold", hjust = 0, size = 11),
        panel.grid.major = element_line(colour = "grey80", linewidth = 0.01),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 11),
        legend.position = "none")
    
figure_diel

# 1. Overall: morning peak -----------------------------------------------------

overall_morning_peak <- combined_predictions |>
  filter(category == "Overall", between(hour, 4, 10)) |>
  arrange(hour) |>mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

overall_morning_peak

# 2. Brown rat: midday peak ----------------------------------------------------

rat_midday_peak <- combined_predictions |>
  filter(category == "Brown rat", between(hour, 10, 16)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit,
    lower_95 = lower, upper_95 = upper, at_window_edge)

rat_midday_peak

# 3. European rabbit: late-morning peak ----------------------------------------

rabbit_morning_peak <- combined_predictions |>
  filter(category == "European rabbit", between(hour, 8, 14)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

rabbit_evening_peak <- combined_predictions |>
  filter(category == "European rabbit", between(hour, 15, 22)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

rabbit_morning_peak
rabbit_evening_peak

# 4. Long-tailed mice: highest predicted rate -------------------------------------

mice_morning_peak <- combined_predictions |>
  filter(category == "Long-tailed mice", between(hour, 4, 10)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

mice_evening_peak <- combined_predictions |>
  filter(category == "Long-tailed mice", between(hour, 16, 22)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

mice_morning_peak
mice_evening_peak

# 5. Voles: afternoon peak -----------------------------------------------------

vole_afternoon_peak <- combined_predictions |>
  filter(category == "Voles", between(hour, 12, 20)) |>
  arrange(hour) |> mutate(at_window_edge = row_number() %in% c(1L, n())) |>
  slice_max(fit, n = 1, with_ties = FALSE) |>
  transmute(hour_CEST = hour, rate = fit, lower_95 = lower, upper_95 = upper, at_window_edge)

vole_afternoon_peak

# 6. European mole: rate from the selected no-diel model --------------------------------------

mole_rate <- mole_prediction |>
  transmute(rate = predicted_items_per_nest_hour, lower_95, upper_95)

mole_rate



# Save reproducible tables and figures -------------------------------------------------
# No model is refitted and no interval is recalculated in this output block.
write_table <- function(x, filename) readr::write_csv(as.data.frame(x), file.path(table_dir, filename), na = "NA")
tables_to_write <- list(
  Table_1_annual = table_1_annual, Table_1_total = table_1_total,
  Table_S1_prey_composition = species_table_full,
  Figure_S2_occurrence_data = species_occurrence,
  Figure_S3_identification_data = identification_hourly,
  Table_S4_nest_years = table_S4,
  Sampling_effort = sampling_effort,
  Installation_age = installation_age,
  Table_S8_diversity_buffer_effects = diversity_scale_effects,
  Table_S9_diversity_buffer_AIC = diversity_scale_fit,
  Table_S10_diversity_age_sensitivity = diversity_age_comparison,
  Table_S13_rat_buffer_effects = rat_scale_effects,
  Table_S14_rat_buffer_AIC = rat_scale_fit,
  Table_S15_rat_age_sensitivity = rat_age_comparison,
  Figure_S16_observed_hourly_rates = diel_hourly_rates,
  Table_S17_model_comparison = table_S17,
  Table_S18_model_summary = table_S18,
  Table_S19_diagnostics = table_S19,
  Figure_2_predictions = pred_rats,
  Figure_3_predictions = combined_predictions,
  Mole_prediction = mole_prediction)
for (nm in names(tables_to_write)) write_table(tables_to_write[[nm]], paste0(nm, ".csv"))
write_table(bind_rows(
  list(overall_morning = overall_morning_peak, rat_midday = rat_midday_peak,
       rabbit_morning = rabbit_morning_peak, rabbit_evening = rabbit_evening_peak,
       mice_morning = mice_morning_peak, mice_evening = mice_evening_peak,
       vole_afternoon = vole_afternoon_peak), .id = "prediction"), "Reported_peak_rates.csv")

# S6/S12 values are available in these model summaries and stored CI outputs.
# This retains the original calls and avoids additional stochastic CI calculations.
writeLines(capture.output(summary(model_shannon, details = TRUE)), file.path(table_dir, "Table_S6_model_summary.txt"))
writeLines(capture.output(ci_fixed_shannon), file.path(table_dir, "Table_S6_fixed_effect_CI.txt"))
writeLines(capture.output(attr(ci_variance_shannon, "table")$percent), file.path(table_dir, "Table_S6_variance_CI.txt"))
writeLines(capture.output(summary(model_rat, details = TRUE)), file.path(table_dir, "Table_S12_model_summary.txt"))
writeLines(capture.output(ci_intercept_rat), file.path(table_dir, "Table_S12_intercept_CI.txt"))
writeLines(capture.output(attr(ci_variance_rat, "table")$percent), file.path(table_dir, "Table_S12_variance_CI.txt"))
write_table(filter(rat_scale_effects, radius_m == 500), "Table_S12_environmental_effects.csv")

# Save fitted objects for inspection. These fits contain only pseudonymised inputs.
saveRDS(list(shannon = model_shannon, shannon_age = model_shannon_age,
             diversity_scales = diversity_scale_models, rat = model_rat,
             rat_age = model_rat_age, rat_scales = rat_scale_models,
             overall_candidates = activity_models, overall_final = final_model_activity,
             prey_group_models = diel_final_models), file.path(output_dir, "fitted_models.rds"))
saveRDS(list(shannon_fixed = ci_fixed_shannon, rat_intercept = ci_intercept_rat,
             shannon_variance = ci_variance_shannon, rat_variance = ci_variance_rat),
        file.path(output_dir, "confidence_interval_objects.rds"))

figure_objects <- list(Figure_1 = figure_1, Figure_2 = figure_2, Figure_3 = figure_diel,
                       Figure_S2 = figure_S2, Figure_S3 = figure_S3,
                       Figure_S7 = figure_S7, Figure_S16 = figure_S16)
for (nm in names(figure_objects)) {
  ggplot2::ggsave(file.path(figure_dir, paste0(nm, ".pdf")), plot = figure_objects[[nm]],
                 width = 9, height = 6, units = "in")
}


writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
