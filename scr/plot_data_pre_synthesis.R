#' Plot Data. Figure exploration of raw seroprevalence data. Subset of a larger
#' exploration that can be found in scr_scripts
#'
#'
#' @title plot_data

#' @param cleaned_data nested tibble of cleaned data
#'
#' @return tibble of ggplot figures with simple descriptions
#' @author Morgan Kain
#' @export

plot_data <- function(cleaned_data) {
  
sero_data     <- (cleaned_data %>% filter(dataset == "seroprevalence_data") %>% pull(cleaned_data))[[1]]
rvf_outbreaks <- (cleaned_data %>% filter(dataset == "rvf_outbreaks") %>% pull(cleaned_data))[[1]]
  
ggtemp <- sero_data %>% {
  ggplot(., aes(x = Seroprevalence)) +
  geom_histogram() 
}
  
sero_plots <- tibble(
  description = "Histogram of all seroprevalence data"
, plot        = ggtemp %>% list()
)

ggtemp <- sero_data %>% 
  mutate(
    one_sd      = mean(Seroprevalence, na.rm = T) + sd(Seroprevalence, na.rm = T)
    , above_1_sd  = ifelse(Seroprevalence >= one_sd, 1, 0)
  ) %>%
  group_by(Country) %>%
  summarize(
    points_above   = n()
    , prop_abov_mean = length(which(rel_sero_wo0 > 0)) / n()
    , prop_abov_1sd  = length(which(above_1_sd  > 0)) / n()
  ) %>% arrange(desc(
    # prop_abov_mean
    prop_abov_1sd
  )) %>%
  mutate(Country = factor(Country, levels = unique(Country))) %>% {
    ggplot(., aes(
      # prop_abov_mean
      prop_abov_1sd
      , Country)) +
      geom_point(aes(size = points_above)) +
      scale_size_continuous(name = "Data Points") +
      # xlab("Proportion of Seroprevalence Estimates > Overall Mean") +
      xlab("Proportion of Seroprevalence Estimates > Overall Mean + 1SD") +
      theme(
        axis.text.y = element_text(size = 12)
      )
  }
  
sero_plots <- rbind(
  sero_plots
, tibble(
    description = "Countries ranked by the proportion of all seroprevalence studies
    conducted within them whose seroprevalence is > 1sd above the whole Africa
    seroprevalence mean"
  , plot        = ggtemp %>% list()
  )
)

ggtemp <- rvf_outbreaks %>% 
  group_by(Country) %>% 
  summarize(
    n_out = n()
    , t_cases = sum(Cases, na.rm = T)
    , m_cases = max(Cases, na.rm = T)) %>%
  left_join(
    .
    , sero_data %>% 
      group_by(Country) %>%
      filter(Seroprevalence != max(Seroprevalence)) %>%
      group_by(Country, Region, Year) %>%
      summarize(
        N = sum(N), N_pos = sum(N_pos)
      ) %>% 
      mutate(prev = N_pos / N) %>%
      group_by(Country) %>%
      mutate(dev_m = prev - mean(prev)) %>%
      summarize(
        mean_p = mean(prev)
        , var_p = var(prev)
        , max_d  = max(dev_m)
        , n = n()
      ) %>% ungroup()
  ) %>% {
    ggplot(., aes(m_cases, mean_p)) + 
      geom_point(aes(size = n)) +
      geom_text(aes(label = Country), hjust=0, vjust=0, size = 3) +
      scale_size_continuous(name = "Number of
Seroprevalence
Estimates") +
      scale_x_log10() +
      #xlab("Number of Recorded Outbreaks") +
      #xlab("Total Recorded Cases") +
      xlab("Largest Recorded Epidemic") +
      #ylab("Max Difference from Mean Seroprevalence")
      ylab("Mean Seroprevalence")
  }

sero_plots <- rbind(
  sero_plots
  , tibble(
      description = "Comparing the largest recorded epidemics against mean seroprevalence
      at the country level"
    , plot        = ggtemp %>% list()
  )
)

sero_data_summarized <- sero_data %>% 
  filter(Region != "NA") %>%
  group_by(Country, Region, Year) %>%
  summarize(
    N = sum(N), N_pos = sum(N_pos)
  ) %>% 
  mutate(prev = N_pos / N) %>%
  group_by(Country, Region) %>% 
  mutate(n_entry = n()) %>%
  ungroup( ) %>% 
  filter(n_entry > 1) %>% droplevels() %>%
  group_by(Country, Region) %>%
  mutate(
    dev_m      = prev - mean(prev)
    , one_sd     = mean(prev, na.rm = T) + sd(prev, na.rm = T)
    , above_1_sd = ifelse(prev >= one_sd, 1, 0))

sero_data_summarized.s1 <- sero_data_summarized %>%
  filter(above_1_sd == 0) %>%
  summarize(mean_p = mean(prev))

sero_data_summarized.s2 <- sero_data_summarized %>%
  summarize(
    # mean_p = mean(prev)
    var_p = var(prev)
    , max_d  = max(dev_m)
    , n      = n()
  ) 

sero_data_summarized.s <- left_join(sero_data_summarized.s1, sero_data_summarized.s2)

ggtemp <- sero_data_summarized.s %>% {
  ggplot(., aes(mean_p, var_p)) +
    geom_point(aes(colour = Country, size = n)) +
    scale_size_continuous(name = "Seroprevalence-Years") +
    xlab("Mean Seroprevalence") +
    ylab("Variance in Seroprevalence")
}

sero_plots <- rbind(
  sero_plots
  , tibble(
    description = "Comparing mean seroprevalence to variance in seroprevalence 
    at the ADM1 region level within country. For mean seroprevalence all values 
    greater than 1sd above the mean for that ADM1 level are dropped"
  , plot        = ggtemp %>% list()
  )
)

ggtemp <- sero_data_summarized.s %>% {
  ggplot(., aes(mean_p, max_d)) +
    geom_point(aes(colour = Country, size = n)) +
    scale_size_continuous(name = "Seroprevalence-Years") +
    xlab("Mean Seroprevalence") +
    ylab("Largest Deviation from Seroprevalence")
}

sero_plots <- rbind(
  sero_plots
  , tibble(
    description = "Comparing mean seroprevalence to the largest deviation from 
    mean seroprevalence at the ADM1 region level within country. For mean 
    seroprevalence all values greater than 1sd above the mean for that ADM1 level
    are dropped"
  , plot        = ggtemp %>% list()
  )
)
  
small_country_list <- sero_data %>% 
  group_by(Country) %>%
  summarize(ny = n_distinct(Year)) %>%
  filter(ny >= 3) %>% 
  pull(Country)

ggtemp <- sero_data %>% 
  filter(Country %in% small_country_list) %>% 
  filter(Year > 1980) %>% {
    ggplot(., aes(Year, Seroprevalence)) + 
      geom_point(aes(colour = Species, size = N, shape = as.factor(outbreak))) +
      #  geom_line(aes(colour = Species)) +
      scale_shape_discrete(name = "Outbreak") +
      # scale_colour_brewer(palette = "Dark2") +
      xlab("Year") +
      ylab("Seroprevalence") + 
      facet_wrap(~Country) +
      theme(
        axis.text.x = element_text(size = 8)
        , axis.text.y = element_text(size = 10)
        , strip.text.x = element_text(size = 7)
      )
  }

sero_plots <- rbind(
  sero_plots
  , tibble(
    description = "Seroprevalence data from all countries in which at least three
    different years are represented"
  , plot        = ggtemp %>% list()
  )
)

sero_data.r <- sero_data %>% 
  filter(Species != "humans", !is.na(N), !is.na(Country)) %>%
  group_by(Country, Year) %>%
  summarize(
    total_N   = sum(N)
    , total_pos = sum(N_pos)
    , outbreak  = unique(outbreak)
  ) %>%
  mutate(
    seropos = total_pos / total_N
  )

sero_data.filled <- expand.grid(
  Country = unique(sero_data.r$Country)
  , Year    = unique(c(sero_data.r$Year, rvf_outbreaks$Year))
) %>% left_join(
  .
  , sero_data.r %>% dplyr::select(Country, Year, outbreak, seropos)
) %>% arrange(Year, Country) %>%
  ## combining during and after for now
  mutate(
    outbreak = ifelse(outbreak > 0, 1, 0)
  ) %>% left_join(
    .
    , rvf_outbreaks %>% dplyr::select(Country, Year, Cases)
  )

has_specific_outbreak_study <- sero_data %>% 
  group_by(Country, Year) %>% 
  summarize(has_specific_outbreak_study = ifelse(any(outbreak == 1), 1, 0))

has_an_outbreak_study <- sero_data %>% 
  group_by(Country) %>% 
  summarize(has_an_outbreak_study = ifelse(any(outbreak == 1), 1, 0))

has_total_cases <- rvf_outbreaks %>% 
  group_by(Country) %>% 
  summarize(total_cases = sum(Cases, na.rm = T))

has_year_cases <- rvf_outbreaks %>% 
  group_by(Country, Year) %>% 
  summarize(year_cases = sum(Cases, na.rm = T))

isolate_epi <- sero_data.filled %>% 
  dplyr::select(Country
                #, Species
                , Year
                #, N
                , seropos) %>%
  left_join(has_an_outbreak_study) %>% 
  left_join(has_specific_outbreak_study) %>%
  left_join(has_year_cases) %>%
  left_join(has_total_cases) %>% 
  mutate(
    total_cases            = ifelse(is.na(total_cases), 0, total_cases)
    , has_an_outbreak_study  = as.factor(has_an_outbreak_study)
    , has_specific_outbreak_study  = as.factor(has_specific_outbreak_study)
    , some_recorded_cases = ifelse(total_cases > 0, 1, 0) %>% as.factor()
    # , has_cattle          = ifelse(grepl("cattle", Species), "Yes", "No")
  ) %>% filter(!is.na(Country))

ggtemp <- isolate_epi %>% mutate(
  has_an_outbreak_study = plyr::mapvalues(
    has_an_outbreak_study, from = c(0, 1), to = c("No Study", "Has Study")
  )
  , some_recorded_cases = plyr::mapvalues(
    some_recorded_cases, from = c(0, 1), to = c("No Cases", "Has Cases")
  )
) %>% {
  ggplot(., aes(x = seropos)) +
    geom_histogram() + 
    facet_grid(has_an_outbreak_study~some_recorded_cases) +
    xlab("Seropositivity") +
    ylab("Count")
}

sero_plots <- rbind(
  sero_plots
  , tibble(
    description = "Distribution of serorpevalence for different regions based on
    if they have cases and/or a seroprevalence study labeled as an epidemic study
    which means in the year of or year after a recorded outbreak"
  , plot        = ggtemp %>% list()
  )
)

return(sero_plots)

}
