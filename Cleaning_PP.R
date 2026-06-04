library(tidyverse)
library(survival)

# Import demographic data for follow-up information
demog <- read.csv("./gsk_110021_w_demog_v02.csv")%>%
  select(PID, AGEC, CENTER, STRTITT, ENDITTEE, ENDITTSE, DATE_REF)%>%
  mutate(start_dof= STRTITT,
         end_dof = ENDITTSE,
         end_ef = ENDITTEE)

# Import pid data for intervention arm information
pid <- read.csv("./gsk_110021_pid_v02.csv")%>%
  select(PID, GROUP_NB)

# Import dates data for vaccination date
dates <- read.csv("./gsk_110021_w_dates_v02.csv")%>%
  select(PID, RAW_DATE, TYPE_INT, TIT_INT)%>%
  filter(TYPE_INT == "VAC")%>%
  pivot_wider(id_cols = PID, names_from = TIT_INT, values_from = RAW_DATE)
colnames(dates) <- c("PID", "d1", "d2", "d3", "d4")

# Combine baseline data (PP)
data.BL <- left_join(x = pid, y = demog, by = "PID")%>%
  left_join(y = dates, by = "PID")%>%
  mutate(across(c(STRTITT:d4), ~ as.Date(., format = "%d%b%Y")))%>%
  filter(is.na(d3) == F & is.na(d2) == F & is.na(d1) == F)%>%
  filter(AGEC == 1, CENTER != 7)%>% # children only, exclude center 7 (Manghica, Mozambique)
  mutate(d1d2 = as.double(d2-d1),
         d2d3 = as.double(d3-d2),
         d3d4 = as.double(d4-d3),
         end_dof_d3 = as.double(end_dof - d3))%>%
  filter(d1d2 >= 18 & d1d2 <= 42 & d2d3 >= 18 & d2d3 <= 42 & end_dof_d3 > 14)

# Import efficacy data for malaria events

event.clinical  <- read.csv("./gsk_110021_efficacy_v02.csv")%>%
  filter(TEMP >= 37.5 & FINALDEN > 5000)%>%
  mutate(date = as.Date(DATE, format = "%d%b%Y"))%>%
  dplyr::select(PID, date, everything())

# Combine baseline and events
t2w <- 14*12/365.25 # 14 days in unit of month
month = 18
data.join <- left_join(x = data.BL, y = event.clinical, by = "PID")%>%
  arrange(PID, date)%>%
  mutate(event = case_when(is.na(date) == T ~ 0,
                           TRUE ~ 1),
         d3_td = as.double(difftime(d3, as.Date("1960-01-01"), units = "days")),
         DOE = d3_td + 14,
         d3d4 = d3d4*12/365,
         end_dof = as.double(difftime(end_dof, as.Date("1960-01-01"), units = "days")),
         event_td = as.double(difftime(date, as.Date("1960-01-01"), units = "days")))%>%
  group_by(PID)%>%
  distinct(event_td, .keep_all = T)%>%
  ungroup()%>%
  mutate(time = case_when(event !=0 ~ (event_td - DOE)*12/365.25,
                          TRUE ~ (end_dof - DOE)*12/365.25))%>%
  dplyr::select(PID, GROUP_NB, CENTER, DOE, time, event, end_dof, d3d4)%>%
  filter(time > 0)%>%
  #Truncate time for subjects without events
  mutate( time = case_when(
    #1. when d4 missing and follow-up time >= desired *month*
    # then time = desired *month* - 0.5mo
    (event == 0 & is.na(d3d4) == T & time >= month - t2w) ~ (month-t2w) - 0.00000000000001,
    #2. when d4 missing and follow-up time >= desired *month*
    # then time = desired *month* - 0.5mo
    (event == 0 & is.na(d3d4) == T & time < month - t2w) ~ as.double(time) - 0.00000000000001,
    #3. when d4 not missing, follow-up >= time till d4, d3d4 interval ok (<=18.5mo)
    # then time == d3d4 interval - 0.5 mo
    (event == 0 & time >= (d3d4 - t2w) & d3d4 <= month + t2w) ~ d3d4 - t2w - 0.00000000000001,
    #4. when d4 not missing, follow-up >= time till d4, d3d4 too long (>18.5mo)
    # then time = desired *month* - 0.5mo
     (event == 0 & time >= (d3d4 - t2w) & d3d4 > month + t2w) ~ month - t2w - 0.00000000000001,
    #5. when d4 not missing, follow-up < time till d4, d3d4 interval ok (<=18mo)
    # then time = follow-up time
    (event == 0 & time < (d3d4 - t2w) & d3d4 <= month + t2w) ~ as.double(time) - 0.00000000000001,
    #6. when d4 not missing, follow-up time till d4， d3d4 too long (>18.5mo)
    # the time = smaller one in follow-up time and desired *month*-0.5mo
    (event == 0 & time < (d3d4 - t2w) & d3d4 > month + t2w) ~ min(month-t2w, time) - 0.00000000000001,
    TRUE ~ as.double(time)),
  # rewrite follow-up time in month
  end_dof = (end_dof - DOE)*12/365.25,
  follow_up = case_when(
    (is.na(d3d4) == T & end_dof >= month - t2w) ~ month - t2w,
    (is.na(d3d4) == T & end_dof < month - t2w) ~ end_dof,
    (end_dof >= d3d4-t2w & d3d4 <= month+t2w) ~ d3d4 - t2w,
    (end_dof >= d3d4-t2w & d3d4 > month+t2w) ~ month-t2w,
    (end_dof < d3d4-t2w & d3d4 <= month+t2w) ~ end_dof,
    (end_dof < d3d4-t2w & d3d4 > month+t2w) ~ min(month-t2w, end_dof)),
  GROUP_NB = case_when(GROUP_NB == 3 ~ 0,
                       TRUE ~ 1))%>%
  group_by(PID)%>%
  # Assign start time and end time for multiple events
  mutate(start =lag(time))%>%
  ungroup()%>%
  mutate(start = case_when(is.na(start) == T ~ 0, 
                           TRUE ~ start),
         end = case_when(start == 0 & time >= follow_up ~ follow_up - 0.00000000000001,
                         TRUE ~ time),
         event = case_when(start == 0 & time > follow_up ~ 0,
                           TRUE ~ event))%>%
  filter(end <= follow_up)

# Add a row for non-censor subjects with events
event_follow <- filter(data.join, event == 1 & abs(end_dof - time) <= 0.00001) # event time same with follow-up
events <- filter(data.join, event == 1 & end_dof > follow_up & PID %in% event_follow$PID == F)%>%
  group_by(PID)%>%
  summarise(GROUP_NB = last(GROUP_NB),
            CENTER = last(CENTER),
            DOE = last(DOE),
            event = max(event),
            follow_up = max(follow_up))%>%
  mutate(time = follow_up,
         event = 0)

# Add a row for subjects censored early
events.c <- filter(data.join, event == 1 & end_dof <= follow_up & PID %in% event_follow$PID == F)%>%
  group_by(PID)%>%
  summarise(GROUP_NB = last(GROUP_NB),
            CENTER = last(CENTER),
            DOE = last(DOE),
            event = max(event),
            follow_up = max(follow_up),
            time = last(follow_up))%>%
  mutate(event = 0)

# Put together and get modified analysis data
analysis <- data.join%>%
  dplyr::select(PID, GROUP_NB, CENTER, DOE, event, follow_up, time)%>%
  rbind(events, events.c)%>%
  arrange(PID, time)

# Remove events within 14 days of the subject's previous event
data.censor <- filter(analysis, event == 0)
data.events <- filter(analysis, event == 1)%>%
  group_by(PID)%>%
  # Add a group variable to group events within 14 days
  mutate(group = accumulate(time, ~if(.y - .x <= t2w+0.000000000001) .x else .y))%>%
  ungroup()%>%
  group_by(PID, group)%>%
  slice_head(n = 1)%>%
  ungroup()%>%
  dplyr::select(-group)

# Final PP data to process
analysis <- rbind(data.censor, data.events)%>%
  arrange(PID, time)%>%
  group_by(PID)%>%
  # Assign start time and end time for multiple events
  mutate(start = lag(time) + t2w)%>%
  ungroup()%>%
  mutate(start = case_when(is.na(start) == T ~ 0,
                           TRUE ~ start),
         end = case_when(start == 0 & time >= follow_up ~ follow_up,
                         TRUE ~ time))%>%
  filter(end - start > 0)%>%
  group_by(PID)%>%
  mutate(event_count = row_number()-1)%>%
  ungroup()

write.csv(analysis, "./18mo_PP.csv", row.names = F)

eventall <- filter(analysis, event == 1)
event.control <- filter(eventall, GROUP_NB == 0)
event.intervention <- filter (eventall, GROUP_NB == 1)
table((distinct(analysis, PID,.keep_all = T))$CENTER)


##################################### Total VE #################################################

 ph.total <- coxph(Surv(start, end, event) ~ GROUP_NB + cluster(PID) + strata(CENTER),
                   data = analysis, 
                   timefix = FALSE)
 summary(ph.total)
 1-exp(coef(ph.total)[[1]])
 
 
 log_tt <- coxph(Surv(start, end, event) ~ GROUP_NB + cluster(PID) + strata(CENTER) + tt(GROUP_NB),
                 tt = function(x, t, ...) x*log(t),
                 data = analysis, 
                 control = coxph.control(timefix = FALSE))
 summary(log_tt)





