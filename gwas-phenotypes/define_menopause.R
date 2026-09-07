# define the menopausal status for female participants; as well as the hysterectomy and oophorectomy status

# `temp` is the UKB phenotyping dataset

temp <- temp[, c("f.eid", "f.31.0.0", "f.22001.0.0", "f.21003.0.0","f.21003.1.0","f.21003.2.0","f.21003.3.0",
  "f.2724.0.0", "f.3581.0.0","f.3700.0.0", "f.3710.0.0", "f.3720.0.0",
  "f.2724.1.0", "f.3581.1.0", "f.3700.1.0", "f.3710.1.0", "f.3720.1.0",
  "f.2724.2.0", "f.3581.2.0", "f.3700.2.0", "f.3710.2.0", "f.3720.2.0",
  "f.2724.3.0", "f.3581.3.0", "f.3700.3.0", "f.3710.3.0", "f.3720.3.0",
  "f.3591.0.0", "f.2824.0.0", "f.2834.0.0","f.3882.0.0",
  "f.3591.1.0", "f.2824.1.0", "f.2834.1.0","f.3882.1.0",
  "f.3591.2.0", "f.2824.2.0", "f.2834.2.0","f.3882.2.0",
  "f.3591.3.0", "f.2824.3.0", "f.2834.3.0","f.3882.3.0",
  "f.20004.0.0", "f.20011.0.0", "f.20004.1.0", "f.20011.1.0","f.20004.2.0", "f.20011.2.0","f.20004.3.0", "f.20011.3.0",
  "f.3140.0.0", "f.3140.1.0", "f.3140.2.0", "f.3140.3.0"
)]
colnames(temp) <- c(
  "IID", "sex", "genetic_sex", "age_0","age_1","age_2","age_3",
  "menopause_sp_0", "menopause_age_0", "days_last_cycle_0", "cycle_length_0", "menstruating_sp_0",
  "menopause_sp_1", "menopause_age_1", "days_last_cycle_1", "cycle_length_1", "menstruating_sp_1",
  "menopause_sp_2", "menopause_age_2", "days_last_cycle_2", "cycle_length_2", "menstruating_sp_2",
  "menopause_sp_3", "menopause_age_3", "days_last_cycle_3", "cycle_length_3", "menstruating_sp_3",
  "hysterectomy_sp_0", "hysterectomy_age_0", "oophorectomy_sp_0", "oophorectomy_age_0",
  "hysterectomy_sp_1", "hysterectomy_age_1", "oophorectomy_sp_1", "oophorectomy_age_1",
  "hysterectomy_sp_2", "hysterectomy_age_2", "oophorectomy_sp_2", "oophorectomy_age_2",
  "hysterectomy_sp_3", "hysterectomy_age_3", "oophorectomy_sp_3", "oophorectomy_age_3",
  "operation_code_0", "operation_age_0", "operation_code_1", "operation_age_1","operation_code_2", "operation_age_2","operation_code_3", "operation_age_3",
  "pregnant_0", "pregnant_1","pregnant_2", "pregnant_3"
)


# menopause coding: 1=yes, 0=no, 2=not sure, had hysterectomy, 3=not sure, other reason; -3=prefer not to answer
temp$menopause_sp_0[which(temp$menopause_sp_0 < 0)] <- NA
temp$menopause_age_0[which(temp$menopause_age_0 < 0)] <- NA
temp$days_last_cycle_0[which(temp$days_last_cycle_0 < 0)] <- NA
# cycle length: -6 is irregular cycle
temp$cycle_length_0[which(temp$cycle_length_0 < 0 & temp$cycle_length_0 != -6)] <- NA
temp$menstruating_sp_0[which(temp$menstruating_sp_0 < 0)] <- NA
temp$hysterectomy_sp_0[which(temp$hysterectomy_sp_0 < 0)] <- NA
temp$oophorectomy_sp_0[which(temp$oophorectomy_sp_0 < 0)] <- NA
temp$oophorectomy_age_0[which(temp$oophorectomy_age_0 < 0)] <- NA # -1 for Do not know; -3 for prefer not to answer
temp$hysterectomy_age_0[which(temp$hysterectomy_age_0 < 0)] <- NA

temp$menopause_sp_1[which(temp$menopause_sp_1 < 0)] <- NA
temp$menopause_age_1[which(temp$menopause_age_1 < 0)] <- NA
temp$days_last_cycle_1[which(temp$days_last_cycle_1 < 0)] <- NA
# cycle length: -6 is irregular cycle
temp$cycle_length_1[which(temp$cycle_length_1 < 0 & temp$cycle_length_1 != -6)] <- NA
temp$menstruating_sp_1[which(temp$menstruating_sp_1 < 0)] <- NA
temp$hysterectomy_sp_1[which(temp$hysterectomy_sp_1 < 0)] <- NA
temp$oophorectomy_sp_1[which(temp$oophorectomy_sp_1 < 0)] <- NA
temp$oophorectomy_age_1[which(temp$oophorectomy_age_1 < 0)] <- NA # -1 for Do not know; -3 for prefer not to answer
temp$hysterectomy_age_1[which(temp$hysterectomy_age_1 < 0)] <- NA

temp$menopause_sp_2[which(temp$menopause_sp_2 < 0)] <- NA
temp$menopause_age_2[which(temp$menopause_age_2 < 0)] <- NA
temp$days_last_cycle_2[which(temp$days_last_cycle_2 < 0)] <- NA
# cycle length: -6 is irregular cycle
temp$cycle_length_2[which(temp$cycle_length_2 < 0 & temp$cycle_length_2 != -6)] <- NA
temp$menstruating_sp_2[which(temp$menstruating_sp_2 < 0)] <- NA
temp$hysterectomy_sp_2[which(temp$hysterectomy_sp_2 < 0)] <- NA
temp$oophorectomy_sp_2[which(temp$oophorectomy_sp_2 < 0)] <- NA
temp$oophorectomy_age_2[which(temp$oophorectomy_age_2 < 0)] <- NA # -1 for Do not know; -3 for prefer not to answer
temp$hysterectomy_age_2[which(temp$hysterectomy_age_2 < 0)] <- NA

temp$menopause_sp_3[which(temp$menopause_sp_3 < 0)] <- NA
temp$menopause_age_3[which(temp$menopause_age_3 < 0)] <- NA
temp$days_last_cycle_3[which(temp$days_last_cycle_3 < 0)] <- NA
# cycle length: -6 is irregular cycle
temp$cycle_length_3[which(temp$cycle_length_3 < 0 & temp$cycle_length_3 != -6)] <- NA
temp$menstruating_sp_3[which(temp$menstruating_sp_3 < 0)] <- NA
temp$hysterectomy_sp_3[which(temp$hysterectomy_sp_3 < 0)] <- NA
temp$oophorectomy_sp_3[which(temp$oophorectomy_sp_3 < 0)] <- NA
temp$oophorectomy_age_3[which(temp$oophorectomy_age_3 < 0)] <- NA # -1 for Do not know; -3 for prefer not to answer
temp$hysterectomy_age_3[which(temp$hysterectomy_age_3 < 0)] <- NA

females <- temp[which(temp$sex == 0 & temp$genetic_sex == 0), ]

had_oophorectomy_0 <- rep(NA, times = nrow(females))
had_oophorectomy_0[which(females$oophorectomy_sp_0 == 0)] <- 0
had_oophorectomy_0[which(females$oophorectomy_sp_0 == 1)] <- 1
had_oophorectomy_0[which(females$operation_code_0 == 1355 | females$operation_code_0 == 1358)] <- 1
females <- cbind(females, had_oophorectomy_0)

had_oophorectomy_1 <- rep(NA, times = nrow(females))
had_oophorectomy_1[which(females$oophorectomy_sp_1 == 0)] <- 0
had_oophorectomy_1[which(females$oophorectomy_sp_1 == 1)] <- 1
had_oophorectomy_1[which(females$operation_code_1 == 1355 | females$operation_code_1 == 1358)] <- 1
females <- cbind(females, had_oophorectomy_1)

had_oophorectomy_2 <- rep(NA, times = nrow(females))
had_oophorectomy_2[which(females$oophorectomy_sp_2 == 0)] <- 0
had_oophorectomy_2[which(females$oophorectomy_sp_2 == 1)] <- 1
had_oophorectomy_2[which(females$operation_code_2 == 1355 | females$operation_code_2 == 1358)] <- 1
females <- cbind(females, had_oophorectomy_2)

had_oophorectomy_3 <- rep(NA, times = nrow(females))
had_oophorectomy_3[which(females$oophorectomy_sp_3 == 0)] <- 0
had_oophorectomy_3[which(females$oophorectomy_sp_3 == 1)] <- 1
had_oophorectomy_3[which(females$operation_code_3 == 1355 | females$operation_code_3 == 1358)] <- 1
females <- cbind(females, had_oophorectomy_3)

had_hysterectomy_0 <- rep(NA, times = nrow(females))
had_hysterectomy_0[which(females$hysterectomy_sp_0 == 0)] <- 0
had_hysterectomy_0[which(females$hysterectomy_sp_0 == 1)] <- 1
had_hysterectomy_0[which(females$operation_code_0 == 1357 | females$operation_code_0 == 1358 | females$operation_code_0 == 1359)] <- 1
had_hysterectomy_0[which(females$menopause_sp_0 == 2)] <- 1
females <- cbind(females, had_hysterectomy_0)

had_hysterectomy_1 <- rep(NA, times = nrow(females))
had_hysterectomy_1[which(females$hysterectomy_sp_1 == 0)] <- 0
had_hysterectomy_1[which(females$hysterectomy_sp_1 == 1)] <- 1
had_hysterectomy_1[which(females$operation_code_1 == 1357 | females$operation_code_1 == 1358 | females$operation_code_1 == 1359)] <- 1
had_hysterectomy_1[which(females$menopause_sp_1 == 2)] <- 1
females <- cbind(females, had_hysterectomy_1)

had_hysterectomy_2 <- rep(NA, times = nrow(females))
had_hysterectomy_2[which(females$hysterectomy_sp_2 == 0)] <- 0
had_hysterectomy_2[which(females$hysterectomy_sp_2 == 1)] <- 1
had_hysterectomy_2[which(females$operation_code_2 == 1357 | females$operation_code_2 == 1358 | females$operation_code_2 == 1359)] <- 1
had_hysterectomy_2[which(females$menopause_sp_2 == 2)] <- 1
females <- cbind(females, had_hysterectomy_2)

had_hysterectomy_3 <- rep(NA, times = nrow(females))
had_hysterectomy_3[which(females$hysterectomy_sp_3 == 0)] <- 0
had_hysterectomy_3[which(females$hysterectomy_sp_3 == 1)] <- 1
had_hysterectomy_3[which(females$operation_code_3 == 1357 | females$operation_code_3 == 1358 | females$operation_code_3 == 1359)] <- 1
had_hysterectomy_3[which(females$menopause_sp_3 == 2)] <- 1
females <- cbind(females, had_hysterectomy_3)

menstruating_0 <- rep(NA, nrow(females))
menstruating_0[which(females$menstruating_sp_0 == 0)] <- 0
menstruating_0[which(females$menstruating_sp_0 == 1)] <- 1
menstruating_0[which(had_hysterectomy_0 == 1 | had_oophorectomy_0 == 1)] <- 0
females<-cbind(females, menstruating_0)

menstruating_1 <- rep(NA, nrow(females))
menstruating_1[which(females$menstruating_sp_1 == 0)] <- 0
menstruating_1[which(females$menstruating_sp_1 == 1)] <- 1
menstruating_1[which(had_hysterectomy_1 == 1 | had_oophorectomy_1 == 1)] <- 0
females<-cbind(females, menstruating_1)

menstruating_2 <- rep(NA, nrow(females))
menstruating_2[which(females$menstruating_sp_2 == 0)] <- 0
menstruating_2[which(females$menstruating_sp_2 == 1)] <- 1
menstruating_2[which(had_hysterectomy_2 == 1 | had_oophorectomy_2 == 1)] <- 0
females<-cbind(females, menstruating_2)

menstruating_3 <- rep(NA, nrow(females))
menstruating_3[which(females$menstruating_sp_3 == 0)] <- 0
menstruating_3[which(females$menstruating_sp_3 == 1)] <- 1
menstruating_3[which(had_hysterectomy_3 == 1 | had_oophorectomy_3 == 1)] <- 0
females<-cbind(females, menstruating_3)

# check the menopause status of every collection timepoint
table(females$menopause_sp_0)
table(females$menopause_sp_1)
table(females$menopause_sp_2)
table(females$menopause_sp_3)

age_oophorectomy_0 <- females$oophorectomy_age_0
age_oophorectomy_0[which(females$operation_code_0 == 1355 | females$operation_code_0 == 1358)] <- females$operation_age_0[which(females$operation_code_0 == 1355 | females$operation_code_0 == 1358)]

age_oophorectomy_1 <- females$oophorectomy_age_1
age_oophorectomy_1[which(females$operation_code_1 == 1355 | females$operation_code_1 == 1358)] <- females$operation_age_1[which(females$operation_code_1 == 1355 | females$operation_code_1 == 1358)]

age_oophorectomy_2 <- females$oophorectomy_age_2
age_oophorectomy_2[which(females$operation_code_2 == 1355 | females$operation_code_2 == 1358)] <- females$operation_age_2[which(females$operation_code_2 == 1355 | females$operation_code_2 == 1358)]

age_oophorectomy_3 <- females$oophorectomy_age_3
age_oophorectomy_3[which(females$operation_code_3 == 1355 | females$operation_code_3 == 1358)] <- females$operation_age_3[which(females$operation_code_3 == 1355 | females$operation_code_3 == 1358)]

length(age_oophorectomy_0) #  263787
length(which(age_oophorectomy_0< females$age_0)) #  20262
length(which(age_oophorectomy_1 < females$age_0)) # 756
length(which(age_oophorectomy_2 < females$age_0)) # 1584
length(which(age_oophorectomy_3 < females$age_0)) # 87
length(which(age_oophorectomy_0<= females$age_0)) #  20632
length(which(age_oophorectomy_1 <= females$age_0)) # 773
length(which(age_oophorectomy_2 <= females$age_0)) # 1647
length(which(age_oophorectomy_3 <= females$age_0)) # 88

inds <- which((females$had_oophorectomy_0 == 0 | is.na(females$had_oophorectomy_0)) & females$had_oophorectomy_1 == 1) # n=161
length(which(age_oophorectomy_1[inds] < females$age_0[inds])) # 35
table(females$menopause_sp_0[which(age_oophorectomy_1[inds] < females$age_0[inds])]) # 8 0's, 22 1's, 5 2's
length(which(age_oophorectomy_1[inds] <= females$age_0[inds])) # 41
table(females$menopause_sp_0[which(age_oophorectomy_1[inds] <= females$age_0[inds])]) # 9 0's, 26 1's. 5 2's, 1 3's
table(females$had_oophorectomy_0[which(age_oophorectomy_1[inds] < females$age_0[inds])]) # 31 0's, 4 1's
table(females$had_oophorectomy_0[which(age_oophorectomy_1[inds] <= females$age_0[inds])]) # 37 0's, 4 1's

inds <- which((females$had_oophorectomy_0 == 0 | is.na(females$had_oophorectomy_0)) & females$had_oophorectomy_2 == 1) # 654
length(which(age_oophorectomy_2[inds] < females$age_0[inds])) # 108
table(females$menopause_sp_0[which(age_oophorectomy_2[inds] < females$age_0[inds])]) # 26 0's, 64 1's, 10 2's, 7 3's
length(which(age_oophorectomy_2[inds] <= females$age_0[inds])) # 133
table(females$menopause_sp_0[which(age_oophorectomy_2[inds] <= females$age_0[inds])]) # 33 0's, 77 1's, 13 2's, 9 3's
table(females$had_oophorectomy_0[which(age_oophorectomy_2[inds] < females$age_0[inds])]) # 102 0'1, 5 1's
table(females$had_oophorectomy_0[which(age_oophorectomy_2[inds] <= females$age_0[inds])]) # 124 0's, 8 1's

inds <- which((females$had_oophorectomy_0 == 0 | is.na(females$had_oophorectomy_0)) & females$had_oophorectomy_3 == 1) # 33
length(which(age_oophorectomy_3[inds] < females$age_0[inds])) # 5
table(females$menopause_sp_0[which(age_oophorectomy_3[inds] < females$age_0[inds])]) # 2 0's, 2 1's, 1 2's
length(which(age_oophorectomy_3[inds] <=females$age_0[inds])) # 6
table(females$menopause_sp_0[which(age_oophorectomy_3[inds] <=females$age_0[inds])]) # 2 0's, 3 1's, 1 2's
table(females$had_oophorectomy_0[which(age_oophorectomy_3[inds] < females$age_0[inds])]) # 3 0's, 2 1's
table(females$had_oophorectomy_0[which(age_oophorectomy_3[inds] <= females$age_0[inds])]) # 4 0's, 2 1's

age_hysterectomy_0 <- females$hysterectomy_age_0
age_hysterectomy_0[which(females$operation_code_0 == 1357 | females$operation_code_0 == 1358 | females$operation_code_0 == 1359)] <- females$operation_age_0[which(females$operation_code_0 == 1357 | females$operation_code_0 == 1358 | females$operation_code_0 == 1359)]
age_hysterectomy_1 <- females$hysterectomy_age_1
age_hysterectomy_1[which(females$operation_code_1 == 1357 | females$operation_code_1 == 1358 | females$operation_code_1 == 1359)] <- females$operation_age_1[which(females$operation_code_1 == 1357 | females$operation_code_1 == 1358 | females$operation_code_1 == 1359)]
age_hysterectomy_2 <- females$hysterectomy_age_2
age_hysterectomy_2[which(females$operation_code_2 == 1357 | females$operation_code_2 == 1358 | females$operation_code_2 == 1359)] <- females$operation_age_2[which(females$operation_code_2 == 1357 | females$operation_code_2 == 1358 | females$operation_code_2 == 1359)]
age_hysterectomy_3 <- females$hysterectomy_age_3
age_hysterectomy_3[which(females$operation_code_3 == 1357 | females$operation_code_3 == 1358 | females$operation_code_3 == 1359)] <- females$operation_age_3[which(females$operation_code_3 == 1357 | females$operation_code_3 == 1358 | females$operation_code_3 == 1359)]

inds <- which((females$had_hysterectomy_0 == 0 | is.na(females$had_hysterectomy_0)) & females$had_hysterectomy_1 == 1) # 172
length(which(age_hysterectomy_1[inds] < females$age_0[inds])) # 7
length(which(females$menstruating_0[which(age_hysterectomy_1[inds] < females$age_0[inds])]==1)) # 1
inds <- which((females$had_hysterectomy_0 == 0 | is.na(females$had_hysterectomy_0)) & females$had_hysterectomy_2 == 1) # 727
length(which(age_hysterectomy_2[inds] < females$age_0[inds])) # 41
length(which(females$menstruating_0[which(age_hysterectomy_2[inds] < females$age_0[inds])]==1)) # 0
inds <- which((females$had_hysterectomy_0 == 0 | is.na(females$had_hysterectomy_0)) & females$had_hysterectomy_3 == 1) # 37
length(which(age_hysterectomy_3[inds] < females$age_0[inds])) # 3
length(which(females$menstruating_0[which(age_hysterectomy_3[inds] < females$age_0[inds])]==1)) # 0

# check age of self-reported menopause for each instance
inds <- which((females$menopause_sp_0 != 1 | is.na(females$menopause_sp_0)) & females$menopause_sp_1 == 1) # 1359
length(which(females$menopause_age_1[inds] < females$age_0[inds])) # 366
length(which(females$menopause_age_1[inds] <= females$age_0[inds])) # 483

inds <- which((females$menopause_sp_0 != 1 | is.na(females$menopause_sp_0)) & females$menopause_sp_2 == 1) # 6862
length(which(females$menopause_age_2[inds] < females$age_0[inds])) # 1233
length(which(females$menopause_age_2[inds] <= females$age_0[inds])) # 1576

inds <- which((females$menopause_sp_0 != 1 | is.na(females$menopause_sp_0)) & females$menopause_sp_3 == 1) # 562
length(which(females$menopause_age_3[inds] < females$age_0[inds])) # 103
length(which(females$menopause_age_3[inds] <= females$age_0[inds])) # 117

# re-define the menopause status for the first instance
# first, fix the oophotrectomy history
females$oophorectomy_fixed <- females$had_oophorectomy_0 # original collection - self-reported and the operation code
# in later instances, if the age of operation if less than the age at first collection, they should also be had oophorectomy
# we checked that for those in the 1st instance, same oophorectomy age = age at collection, 15.8% above LOD
#  which is similar to those having oophorectomy age < age at collection, 14.8% above LOD, and having oophorectomy age <= age at collection, also 14.8%
# however, for those in later instances and age at oophorectomy = age at the corresponding collection:
#  instance 1: 29.4%; instance 2: 33.9%; instance 3: only 2 with low E2 level... (the two persons are age 58 and 60)
females$oophorectomy_fixed[which(females$oophorectomy_age_1 < females$age_0)] <- 1
females$oophorectomy_fixed[which(females$oophorectomy_age_2 < females$age_0)] <- 1
females$oophorectomy_fixed[which(females$oophorectomy_age_3 < females$age_0)] <- 1

females$hysterectomy_fixed <- females$had_hysterectomy_0 # original collection - self-reported and the operation code
females$hysterectomy_fixed[which(females$hysterectomy_age_1 < females$age_0)] <- 1
females$hysterectomy_fixed[which(females$hysterectomy_age_2 < females$age_0)] <- 1
females$hysterectomy_fixed[which(females$hysterectomy_age_3 < females$age_0)] <- 1


# then update the menopausal status for instance 0
# note that, field 3581 is actually the age of last menstruation, i.e., not exactly the age of menopause
# to be precise, menopause is having >12 months without menstruation
# therefore, we might prefer not to include those with menopause_age==currrent age as postmenopausal
# for those with menopause_age==current age at 1st instance, they could be perimenopause
# likewise, cycle length > 40 or < 22, irregular cycle, days since last cylce > 40, could be perimenopausal
# LIMITATION: unable to allocate the cycle phase for perimenopausal individuals
menopause <- rep(NA, nrow(females))

menopause[which(females$menopause_sp_0 == 1)] <- 1
menopause[which(females$menopause_age_0 < females$age_0-1)] <- 1
menopause[which(females$menopause_age_1 < females$age_0-1)] <- 1
menopause[which(females$menopause_age_2 < females$age_0-1)] <- 1
menopause[which(females$menopause_age_3 < females$age_0-1)] <- 1

menopause[which(females$menopause_age_0 == females$age_0 | females$menopause_age_0 == females$age_0-1)] <- 2
menopause[which(females$menopause_age_1 == females$age_0 | females$menopause_age_1 == females$age_0-1)] <- 2
menopause[which(females$menopause_age_2 == females$age_0 | females$menopause_age_2 == females$age_0-1)] <- 2
menopause[which(females$menopause_age_3 == females$age_0 | females$menopause_age_3 == females$age_0-1)] <- 2

menopause[which(females$menopause_sp_0 == 1 & (females$menopause_sp_1 ==0|females$menopause_sp_2 ==0|females$menopause_sp_3 ==0))] <- 2

females$days_last_cycle_0[which(females$days_last_cycle_0 < 4 & menstruating_0 != 1)] <- females$days_last_cycle_0[which(females$days_last_cycle_0 < 4 & menstruating_0 != 1)] + 3
menopause[which(females$menopause_sp_0 ==0 | females$menstruating_0==1)] <- 0
menopause[which(females$cycle_length_0 < 23 | females$cycle_length_0 > 40 | females$cycle_length_0 == -6 | females$days_last_cycle_0 > 40)] <- 2

menopause[which(females$oophorectomy_fixed == 1)] <- 1

# reduce number of NA, make default status by age; above 55, group as postmenopausal
menopause[which(is.na(menopause)&females$age_0 > 55)] <- 1

menopause[which(is.na(menopause)&females$age_0 < 45)] <- 0
menopause[which(is.na(menopause))] <- 2


# collect the dataframe for menopausal status, menstruating, days since lasy cycle, oophorectomy and hysterectomy
females_data <- data.frame(IID=females$IID, menopause=menopause, days_last_cycle=females$days_last_cycle_0, menstruating=females$menstruating_0, oophorectomy=females$oophorectomy_fixed, hysterectomy=females$hysterectomy_fixed)
write.table(females_data, file="females_mp_status.txt", row.names=FALSE, quote=FALSE, sep="\t")
