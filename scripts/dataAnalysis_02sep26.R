# Hi Manuel,
# first are a bunch of comments which I just leave in - you can probabily ignore them.
# Then comes the script where data and packages are loaded and some variables are calculated.
# It just occurred to me that interaction terms are not centered. This might have to be done before interpreting interaction models.
# Then the models we ran. Here some brief explanation for the variables (where necessary):

# > names(df)
# [1] "trial_number"                      
# [2] "id"                                
# [3] "study_phase" # Whether trials are part of the study phase. Not sure we kicked that out!                      
# [4] "keep_trial"  # Marks trials with FALSE if not to keep. We might have to check whether this pertains to any trials except the training trials.                      
# [5] "balloon_bin"                       
# [6] "balloon_center_x"                  
# [7] "click_x"                           
# [8] "absolute_click_distance" # our target variable: accuracy of the mouse click          
# [9] "timestamp_trialstart"              
# [10] "timestamp_click"  
# [11] "responsetime_ms"  # We have not yet thrown in response time into the exploratory analysis. I can also do that or we can do it togehter at a later point.                                  
# [12] "balloon_center_y"                  
# [13] "click_y"                           
# [14] "mean_angle"  # average angle of saccades going from eye to hedge region and back                      
# [15] "sd_angle"   # sd of such angles                       
# [16] "last_end_x"                        
# [17] "last_end_y"                        
# [18] "last_angle" # last of such angles measures                       
# [19] "last_end_index" # distance of last fixation before trial end                   
# [20] "eyes_n_saccades"                   
# [21] "eyes_fixation_duration"            
# [22] "eyes_sd_fixation_location"         
# [23] "eyes_mean_fixation_location_x"     
# [24] "eyes_mean_fixation_location_y"     
# [25] "hedge_n_saccades"                  
# [26] "hedge_fixation_duration"           
# [27] "hedge_sd_fixation_location"        
# [28] "hedge_mean_fixation_location_x"    
# [29] "hedge_mean_fixation_location_y"    
# [30] "cross_ROI_n_saccades"    # number saccades between eye and hedge region
# [31] "true_angle"                        
# [32] "true_angle_minus_mean_angle"       
# [33] "absolute_balloon_center_distance_x"


# ToDo list:
# check out preregistration im OSF!!!
# Information accumulation model for the data (diffusion model style...); meta-cognitive...bla...influences search time
# hede fixation duration missing.... ????
# Saccaden von Hecke zur Augen und vice versa: ok
# Note: for angle, radians is 0 when eye movement goes straight vertically down, positive when going 
#       to the right side, negative when going to the left side
# Do bias analysis as well: Mean angle of fixations should, on average, equal the true angle.

# Do the following models:
# Key models:
#       - DV: (mean of difference values of true angle with gaze angle) ~ 0 #(on average)
#       - DV: (mean of fixations in hedge region (x-coordinate)) ~ click position
#       - DV: (absolute click distance) ~ SD of the difference values of true angle with gaze angles
#       - DV: (mean of difference values of true angle with gaze angle) ~ fixation number / trial number
#       - DV: (SD of fixations in hedge region) ~ absolute of (target position - center coordinate...Manual says: 960 - mean is 980 though)
# Explorative models:
#       - DV: (absolute click distance) ~ n_fixations_in_hedge_region * trial number 
#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
#       - various models that test only the last saccade angle, fixation duration, fixation position as predictors...
#       - relation among target position, click position and average/last fixation position...
# ==> replicate after exploring; preregister!!!
# ==> kinder-eye-tracking (zumindest kleines sample...)


# wipe workspace
rm(list=ls())

# set working directory
#setwd("/Users/sebastianwallot/Documents/Projekte/TANGO/fixations and saccades/03_fix-sac/")

# load packages
library(Matrix)
library(lme4)
library(lmerTest)
library(interactions)

# load data
load("../data/TANGO_df_02sep26.RData")
df = TANGO_df

# select data from test phase only
df = df[df$study_phase == "test",]

# calculate various variables
# True angle in radians
dx <- df$balloon_center_x - 1000
dy <- (df$balloon_center_y+680)
true_angle_rad <- atan2(dx, dy)
df$true_angle = true_angle_rad

# compute difference variable
df$balloon_center_x_minus_last_end_x = df$balloon_center_x - df$last_end_x
df$balloon_center_x_hedge_mean_fixation_location_x = df$balloon_center_x - df$hedge_mean_fixation_location_x
df$true_angle_minus_mean_angle = df$true_angle - df$mean_angle
df$absolute_balloon_center_distance_x = abs(df$balloon_center_x - 980)


## MODELS FOR SANITY CHECKS
# run model with last fixation
m01 = lmer(balloon_center_x_minus_last_end_x ~ 1 + (1 |id) + (1 |trial_number), data = df)
summary(m01)

# run model with average fixation
m02 = lmer(balloon_center_x_hedge_mean_fixation_location_x ~ 1 + (1 |id) + (1 |trial_number), data = df)
summary(m02)

# run model with angle
m03 = lmer(true_angle_minus_mean_angle ~ 1 + (1 |id) + (1 |trial_number), data = df)
summary(m03)

# run model with click distance
m04 = lmer(absolute_click_distance ~ 1 + (1 |id) + (1 |trial_number), data = df)
summary(m04)

## CORE HYPTHESIS: SD AND ACCURRACY 
# (SD of fixations in hedge region) ~ absolute of (target position - center coordinate...Manual says: 960 - mean = 980 though)
m05 = lmer(hedge_sd_fixation_location ~ absolute_balloon_center_distance_x + (1 |id) + (1 |trial_number), data = df)
summary(m05)

## VARIOUS FOLLOW-UP MODELS
# DV: (absolute click distance) ~ n_fixations_in_hedge_region 
m06 = lmer(absolute_click_distance ~ hedge_n_saccades + (1 |id) + (1 |trial_number), data = df)
summary(m06)

# ...include trial number as well...
m07 = lmer(absolute_click_distance ~ hedge_n_saccades * trial_number + (1 |id) + (1 |trial_number), data = df)
summary(m07)

# DV: (absolute click distance) ~ eyes_n_saccades * trial number -> ??? variable eye_n_saccades needs to be re-calculated!!!
m08 = lmer(absolute_click_distance ~ cross_ROI_n_saccades + (1 |id) + (1 |trial_number), data = df)
summary(m08)

# look at effects of absolute distance of balloon from center coordinate
m08.1 = lmer(cross_ROI_n_saccades ~ absolute_balloon_center_distance_x + (1 |id) + (1 |trial_number), data = df)
summary(m08.1)

m08.2 = lmer(eyes_n_saccades ~ absolute_balloon_center_distance_x + (1 |id) + (1 |trial_number), data = df)
summary(m08.2)

# DV: (absolute click distance) ~ eyes_n_saccades * trial number -> ??? variable eye_n_saccades needs to be re-calculated!!!
m09 = lmer(absolute_click_distance ~ eyes_n_saccades + (1 |id) + (1 |trial_number), data = df)
summary(m09)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m10 = lmer(absolute_click_distance ~ hedge_fixation_duration + (1 |id) + (1 |trial_number), data = df)
summary(m10)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m11 = lmer(absolute_click_distance ~ eyes_fixation_duration + (1 |id) + (1 |trial_number), data = df)
summary(m11)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m12 = lmer(absolute_click_distance ~ eyes_n_saccades * hedge_n_saccades + (1 |id) + (1 |trial_number), data = df)
summary(m12)

m12.1 = lmer(absolute_click_distance ~ eyes_fixation_duration * hedge_fixation_duration + (1 |id) + (1 |trial_number), data = df)
summary(m12.1)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m13 = lmer(absolute_click_distance ~ last_end_index + (1 |id) + (1 |trial_number), data = df)
summary(m13)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m14 = lmer(absolute_click_distance ~ true_angle_minus_mean_angle + (1 |id) + (1 |trial_number), data = df)
summary(m14)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m15 = lmer(absolute_click_distance ~ eyes_fixation_duration + hedge_fixation_duration + eyes_n_saccades + hedge_n_saccades + cross_ROI_n_saccades + last_end_index + true_angle_minus_mean_angle + (1 |id) + (1 |trial_number), data = df)
summary(m15)

#       - various models that test DV: (absolute click distance) ~ ...various combinations of eyes_fixation_duration, hedge_fixation_duration
m16 = lmer(true_angle_minus_mean_angle ~ cross_ROI_n_saccades + (1 |id) + (1 |trial_number), data = df)
summary(m16)

# in how var are the effects driven/modulated by balloon distance from center?
m17 = lmer(absolute_click_distance ~ eyes_fixation_duration * absolute_balloon_center_distance_x + (1 |id) + (1 |trial_number), data = df)
summary(m17)












