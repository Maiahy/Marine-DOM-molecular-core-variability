#A shared molecular core and environmentally structured variability across the marine dissolved organic matter pool

#CORE METABOLOME:
#This code aim to identify waht is the core metabolome of the South Atlantic Ocean. 

####1) DATA LOADING ####
library(here)
base_path <- here()
base_path
Input_files_path <- file.path(base_path, "1_Input_files")
Output_files <- file.path(base_path, "2_Output_files")


#Loading of the packages:
library(pander)
library(magrittr)
library(ggplot2)
library(tidyverse)
library(readxl)
library(tidyr)
library(dplyr)
library(vegan)
library(MASS)
library(ade4)
library(dplyr)
library(janitor)
library(tibble)
library(multcompView)
library(dplyr)
library(ggtext)
library(ggplot2)
library(janitor)

#Download the metadata from the MetaboLights repository:
options(timeout = 3600)
download.file(
  "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS14508/FILES/SUPPLEMENTARY_FILES/1_Metadata/Metadata.txt",
  destfile = file.path(Input_files_path, "metadata.txt"),
  mode = "wb"
)
metadata1 <- read.table(
  file.path(Input_files_path,
            "metadata.txt"),
  sep = "\t"
) %>%
  row_to_names(row_number = 1) 


####2) Correction of the metadata ####

#####2.a) Depths as mumerical values ####
#Ensure depth exists under a numerical form:
colonnes <- as.data.frame(colnames(metadata1))
unique(metadata1$ESSENTIAL_elevation_nominal_median_m)
convert_depth <- function(x) {
  if (grepl("-", x)) {
    bounds <- strsplit(x, "-")[[1]]
    return(mean(as.numeric(bounds)))
  } else {
    return(as.numeric(x))
  }
}
metadata2 <- metadata1
metadata2$ESSENTIAL_depth_numeric <- 
  sapply(metadata1$ESSENTIAL_elevation_nominal_median_m, convert_depth)
unique(metadata2$depth_numeric)

my_table <- as.data.frame(table((metadata1$ESSENTIAL_elevation_nominal_median_m))) #336 without value initially
sum(is.na(metadata2$depth_numeric)) # 336 NAs after transformation! Everything is ok.
my_table2 <- as.data.frame(table((metadata2$depth_numeric)))

#####2.b) Correction of the metadata ####

# Four samples presented inconsistencies between the curated metadata
# and the original sampling logsheets:
#SAMEA7935125
#SAMEA7935126
#SAMEA7913820
#SAMEA7950833

# Corrections were applied manually based on inspection of the original
# Tara AtlantECO logsheets.

# Environmental variables that could not be assigned unambiguously
# were replaced by NA.

#And to turn some columns to NAs:
colnames(metadata2)


samples_to_correct <- c(
  "SAMEA7935125",
  "SAMEA7935126",
  "SAMEA7913820",
  "SAMEA7950833"
)

cols_to_NA <- c(
  "CTD_sensor_depth_m_median",
  "CTD_sensor_depth_m_minimum",
  "CTD_sensor_depth_m_maximum",
  "CTD_temperature_degC_median",
  "CTD_temperature_degC_minimum",
  "CTD_temperature_degC_maximum",
  "CTD_salinity_psu_median",
  "CTD_salinity_psu_minimum",
  "CTD_salinity_psu_maximum",
  "CTD_oxygen_percent_median",
  "CTD_oxygen_percent_minimum",
  "CTD_oxygen_percent_maximum",
  "CTD_fluorescence_mgm3_median",
  "CTD_fluorescence_mgm3_minimum",
  "CTD_fluorescence_mgm3_maximum",
  "TSG_sea_surface_salinity_psu",
  "TSG_sea_surface_temperature_degC",
  "METEO_air_temperature_degC",
  "METEO_wind_direction_degree",
  "METEO_wind_speed_knots",
  "METEO_air_pressure_hectopascals",
  "QC_flag_CTD_source_accuracy",
  "QC_flag_CTD_source_data",
  "QC_flag_CTD_source_granularity",
  "event_geo_source_midpoint",
  "Code_total_operator"
)


metadata2[
  metadata2$ESSENTIAL_sample_id %in% samples_to_correct,
  cols_to_NA
] <- NA

metadata2 %>%
  filter(ESSENTIAL_sample_id %in% samples_to_correct) %>%
  dplyr::select(
    ESSENTIAL_sample_id,
    all_of(cols_to_NA)
  )


#In addtion, the station is uncrorrect for some of the stations... We are correcting it manually!
metadata2 <- metadata2 %>%
  mutate(
    ESSENTIAL_station_label = if_else(
      ESSENTIAL_sample_id %in% c("SAMEA7935125", "SAMEA7935126"),
      "MMA-126",
      ESSENTIAL_station_label
    ),
    ESSENTIAL_event_latitude_N_midpoint = if_else(
      ESSENTIAL_sample_id %in% c("SAMEA7935125", "SAMEA7935126"),
      -17.9464,
      as.numeric(ESSENTIAL_event_latitude_N_midpoint)
    ),
    ESSENTIAL_event_longitude_E_midpoint = if_else(
      ESSENTIAL_sample_id %in% c("SAMEA7935125", "SAMEA7935126"),
      8.1192,
      as.numeric(ESSENTIAL_event_longitude_E_midpoint)
    ),
    event_label = if_else(
      ESSENTIAL_sample_id %in% c("SAMEA7935125", "SAMEA7935126"), #the event label was wrong too...
      NA_character_,
      event_label
    )
  )

#for the sample SAMEA7913820 the date of collection is wrong in the metadata...
metadata2 <- metadata2 %>%
  mutate(
    ESSENTIAL_event_datetime_midpoint = if_else(
      ESSENTIAL_sample_id == "SAMEA7913820",
      NA_character_,
      ESSENTIAL_event_datetime_midpoint
    ),
    event_label = if_else(
      ESSENTIAL_sample_id == "SAMEA7913820",
      NA_character_,
      event_label
    )
  )


#The sample SAMEA7950833 indeed belongs to the station 75!
metadata2 <- metadata2 %>%
  mutate(
    ESSENTIAL_station_label = if_else(
      ESSENTIAL_sample_id == "SAMEA7950833",
      "MMA-075",
      ESSENTIAL_station_label
    ),
    ESSENTIAL_event_latitude_N_midpoint = if_else(
      ESSENTIAL_sample_id == "SAMEA7950833",
      -64.3145,
      as.numeric(ESSENTIAL_event_latitude_N_midpoint)
    ),
    ESSENTIAL_event_longitude_E_midpoint = if_else(
      ESSENTIAL_sample_id == "SAMEA7950833",
      -53.7880,
      as.numeric(ESSENTIAL_event_longitude_E_midpoint)
    ),
    event_label = if_else(
      ESSENTIAL_sample_id == "SAMEA7950833",
      NA_character_,
      event_label
    )
  )

####3) Creation of the extraction replicates ####

feature_metadata_clean2 <- metadata2 %>%
  mutate(
    extraction_replicate_group = if_else(
      ESSENTIAL_sample_type == "Sample",
      paste(
        ESSENTIAL_station_label,
        log_samples_with_barcode,
        ESSENTIAL_event_datetime_midpoint,
        ESSENTIAL_event_latitude_N_midpoint,
        ESSENTIAL_event_longitude_E_midpoint,
        ESSENTIAL_elevation_nominal_median_m,
        sep = "_"
      ),
      NA_character_
    )
  ) %>%
  mutate(
    extraction_replicate_group = as.character(
      match(
        extraction_replicate_group,
        unique(na.omit(extraction_replicate_group))
      )
    )
  )

colnames(feature_metadata_clean2)
unique(feature_metadata_clean2$ESSENTIAL_sample_type)

colnames(feature_metadata_clean2)


unique(feature_metadata_clean2$extraction_replicate_group) #267 unique samples !
check <- feature_metadata_clean2 %>%
  count(extraction_replicate_group, sort = TRUE) #Max four replicates per sample!

####4) Creation of the injection replicates ####


feature_metadata_clean2 <- feature_metadata_clean2 %>%
  mutate(
    injection_replicate_group = if_else(
      ESSENTIAL_sample_type %in% c("Sample", "DDA", "Blank", "QC"),
      as.character(
        match(
          paste(ESSENTIAL_sample_type, ESSENTIAL_sample_id, sep = "_"),
          unique(
            paste(
              ESSENTIAL_sample_type,
              ESSENTIAL_sample_id,
              sep = "_"
            )[!is.na(ESSENTIAL_sample_id)]
          )
        )
      ),
      NA_character_
    )
  )

colnames(feature_metadata_clean2)

####5) Organisation of the metadata columns ####

feature_metadata_clean2 <- feature_metadata_clean2 %>%
  rename(
    injection_replicate_part = technical_replicate
  )

colnames(feature_metadata_clean2)
feature_metadata_clean2 <- feature_metadata_clean2 %>%
  relocate(
    file_name,
    ESSENTIAL_sample_id,
    ESSENTIAL_sample_type,
    protocol_replicate_or_part,
    injection_replicate_part,
    extraction_replicate_group,
    injection_replicate_group,
    protocol_feature,
    ESSENTIAL_station_label,
    ESSENTIAL_event_datetime_midpoint,
    ESSENTIAL_event_latitude_N_midpoint,
    ESSENTIAL_event_longitude_E_midpoint,
    ESSENTIAL_elevation_nominal_median_m,
    ESSENTIAL_depth_numeric,
    ESSENTIAL_event_feature_day_night,
    project_topical_study_label,
    station_label_2,
    station_feature,
    elevation_label,
    elevation_feature,
    event_label,
    campaign_label,
    elevation_nominal_minimum_m,
    elevation_nominal_maximum_m,
    Volume_L,
    Volume_normalization_factor,
    event_feature_target_analysis_types,
    event_feature_elevation,
    protocol_label,
    project_label,
    log_samples_with_barcode,
    campaign_documentation_url,
    CTD_sensor_depth_m_median,
    CTD_sensor_depth_m_minimum,
    CTD_sensor_depth_m_maximum,
    CTD_temperature_degC_median,
    CTD_temperature_degC_minimum,
    CTD_temperature_degC_maximum,
    CTD_salinity_psu_median,
    CTD_salinity_psu_minimum,
    CTD_salinity_psu_maximum,
    CTD_oxygen_percent_median,
    CTD_oxygen_percent_minimum,
    CTD_oxygen_percent_maximum,
    CTD_fluorescence_mgm3_median,
    CTD_fluorescence_mgm3_minimum,
    CTD_fluorescence_mgm3_maximum,
    TSG_sea_surface_salinity_psu,
    TSG_sea_surface_temperature_degC,
    METEO_air_temperature_degC,
    METEO_wind_direction_degree,
    METEO_wind_speed_knots,
    METEO_air_pressure_hectopascals,
    QC_flag_CTD_source_accuracy,
    QC_flag_CTD_source_data,
    QC_flag_CTD_source_granularity,
    event_geo_source_midpoint,
    curation_provenance_confusion,
    curation_exception,
    off_loaded_in,
    off_loaded_on,
    shipped_to_analysis_labs_on,
    shipping_box_reference,
    Code_onboard_operator,
    Code_inlab_operator,
    Code_total_operator,
    solvent,
    MeOH_added_uL,
    Evaporation_status,
    MeOH_added_uL_DDA,
    Modified_DDA_sample,
    protocol.analysis.lab,
    initials_operator,
    batch_identifier,
    batch_identifier2,
    batch_identifier3,
    column,
    ionisation_polarity,
    Date_injection,
    Time_injection,
    Injection_order
  )

# Check the final column order
colnames(feature_metadata_clean2)


####6) Replace empty cells with NA ####

feature_metadata_clean2 <- feature_metadata_clean2 %>%
  mutate(
    across(
      where(is.character),
      ~ if_else(trimws(.x) == "", NA_character_, .x)
    )
  )

####7) Export of the metadata ####

#create a text file with :
write.table(feature_metadata_clean2, file = file.path(Output_files, "metadata_edited.txt"), 
            row.names=F,quote=F,sep= "\t")


check <- feature_metadata_clean2 %>%
  filter(
    file_name == "20240114_MH_MALLMB02B4R3_C18_posneg_MeOH_Sample_SAMEA7950653_R01_R3.mzML"
  ) %>%
  dplyr::select(
    file_name,
    ESSENTIAL_sample_id,
    ESSENTIAL_depth_numeric,
    ESSENTIAL_sample_type,
    protocol_replicate_or_part,
    injection_replicate_part,
    extraction_replicate_group,
    injection_replicate_group
  )
