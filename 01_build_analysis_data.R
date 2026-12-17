# Build private analysis objects from the source workbooks and verified private adjudication records.
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")
files<-c(files,treatment_totals='treatment_totals.xlsx')

# Source IDs are retained unchanged. Manuscript IDs 20:40 correspond to the
# explicitly recorded presentation-source IDs 1:21; the manuscript cohort is
# then defined from manuscript ID, never from row order.
cohort_map<-function() read_source('presentation') %>%
 transmute(
  ptid,
  cohort_map_source_id=as.integer(id),
  manuscript_id=as.integer(id)+19L,
  manuscript_cohort=manuscript_id%in%20:39,
  exclusion_reason=if_else(manuscript_cohort,'','manuscript ID outside 20:39')
 )

e<-read_source('infusion') %>%
 mutate(
  source_row=row_number()+1,
  rate_mLh=suppressWarnings(as.numeric(infusionrate_mLh)),
  infusion_original=infusion,
  infusion_type=c('BES','G50','NaCl3')[match(infusion,c('BES (ml / h)','Gluc 50 % (ml/h)','NaCl 3 % (ml/h)'))]
 )
l<-read_source('labs') %>% mutate(source_row=row_number()+1)
p<-read_source('presentation')
cohort<-p %>% select(ptid,id) %>% rename(presentation_id=id)
map<-cohort_map()
manuscript_map<-map %>% filter(manuscript_cohort)
stopifnot(
 !anyDuplicated(map$ptid),
 !anyDuplicated(map$cohort_map_source_id),
 !anyDuplicated(map$manuscript_id),
 setequal(e$ptid,map$ptid),
 setequal(l$ptid,map$ptid),
 setequal(manuscript_map$manuscript_id,20:39),
 nrow(manuscript_map)==20,
 n_distinct(manuscript_map$manuscript_id)==20,
 n_distinct(manuscript_map$ptid)==20
)

episodes<-map_dfr(cohort$ptid,function(pid){
 b<-e %>% filter(ptid==pid,infusion_type=='BES') %>% arrange(datetime,source_row)
 timed<-b %>% filter(!is.na(datetime))
 st<-if(nrow(timed)) timed$datetime[1] else as.POSIXct(NA)
 zeros<-timed %>% filter(datetime>st,!is.na(rate_mLh),rate_mLh==0)
 en<-if(nrow(zeros)) zeros$datetime[1] else as.POSIXct(NA)
 dur<-as.numeric(difftime(en,st,units='hours'))
 flags<-c(
  if(sum(timed$rate_mLh==0,na.rm=TRUE)>1) 'multiple zero events',
  if(nrow(timed)&&isTRUE(timed$rate_mLh[1]==0)) 'first BES event is zero; inspect zero before positive',
  if(!nrow(zeros)) 'missing subsequent explicit stop',
  if(anyDuplicated(timed$datetime)) 'duplicate same-time BES events',
  if(!is.na(dur)&&(dur<=0||dur>48)) 'duration outside review screen (0,48] h',
  if(any(is.na(b$datetime))) 'untimed source rows retained'
 )
 tibble(
  id=cohort$presentation_id[cohort$ptid==pid],ptid=pid,
  first_BES_timestamp=st,
  first_BES_rate=if(nrow(timed)) timed$rate_mLh[1] else NA_real_,
  first_BES_zero_timestamp=en,treatment_duration_h=dur,
  number_BES_events=nrow(timed),number_BES_source_rows=nrow(b),
  start_resolved=!is.na(st),end_resolved=!is.na(en),comments=paste(flags,collapse='; ')
 )
})
out(episodes,'qc/treatment_episode_qc.csv')
early<-e %>%
 filter(!is.na(datetime),infusion_type!='BES') %>%
 left_join(episodes %>% select(ptid,first_BES_timestamp),by='ptid') %>%
 mutate(hours_before_BES=as.numeric(difftime(first_BES_timestamp,datetime,units='hours'))) %>%
 filter(hours_before_BES>0)
out(early,'qc/infusion_events_before_BES_start.csv')
for(pid in unique(early$ptid)) {
 i<-match(pid,episodes$ptid)
 gap<-max(early$hours_before_BES[early$ptid==pid])
 episodes$comments[i]<-paste(episodes$comments[i],sprintf('non-BES event %.3f h before first BES; no origin correction applied',gap),sep='; ')
}
out(episodes,'qc/treatment_episode_qc.csv')
ep<-episodes %>% transmute(ptid,treatment_start=first_BES_timestamp,treatment_end=first_BES_zero_timestamp,treatment_duration_h)
attach_episode<-function(d,t) d %>%
 left_join(ep,by='ptid') %>%
 mutate(
  TIME_h=as.numeric(difftime(.data[[t]],treatment_start,units='hours')),
  episode_membership_resolved=!is.na(TIME_h)&!is.na(treatment_duration_h),
  within_protocol_episode=episode_membership_resolved&TIME_h>=0&TIME_h<=treatment_duration_h
 )
l<-attach_episode(l,'sampling_datetime') %>% mutate(Osm_calc=2*Na+Gluc,Osm_diff=Osm-Osm_calc)
e<-attach_episode(e,'datetime') %>%
 arrange(ptid,infusion_type,datetime,source_row) %>%
 group_by(ptid,infusion_type) %>%
 mutate(
  previous_rate_mLh=lag(rate_mLh),
  rate_change=!is.na(rate_mLh)&!is.na(previous_rate_mLh)&rate_mLh!=previous_rate_mLh,
  repeated_identical_rate=!is.na(rate_mLh)&!is.na(previous_rate_mLh)&rate_mLh==previous_rate_mLh,
  explicit_zero=!is.na(rate_mLh)&rate_mLh==0&!is.na(datetime)
 ) %>% ungroup()

# General source-level QC retains patients outside the manuscript cohort.
out(l %>% select(id,ptid,source_row,sampling_datetime,TIME_h,Na,Gluc,Osm,Osm_calc,Osm_diff,within_protocol_episode),'qc/osmolality_comparison.csv')
osmq<-l %>% group_by(ptid) %>% summarise(n_comparable=sum(!is.na(Osm_diff)),median_diff=q(Osm_diff,.5),minimum_diff=safe_min(Osm_diff),maximum_diff=safe_max(Osm_diff),maximum_absolute_diff=safe_max(abs(Osm_diff)),n_beyond_rounding=sum(abs(Osm_diff)>.0500001,na.rm=TRUE),.groups='drop')
out(osmq,'qc/osmolality_discrepancy_summary.csv')

# BE remains untouched in the raw laboratory data but is not a manuscript
# analysis variable and is excluded from manuscript-oriented lab QC summaries.
long<-l %>% pivot_longer(c(hco3,K,ph,Na,Gluc,Osm,Osm_calc),names_to='variable',values_to='value')
out(long %>% group_by(variable) %>% group_modify(~summary_num(.x$value)),'qc/lab_ranges_by_variable.csv')
bounds<-tibble(
 variable=c('hco3','K','ph','Na','Gluc','Osm','Osm_calc'),
 lower=c(0,1,6.5,100,0,180,180),
 upper=c(50,10,7.8,180,100,450,450)
)
out(long %>% left_join(bounds,by='variable') %>% filter(!is.na(value)&(value<lower|value>upper)) %>% select(ptid,id,source_row,variable,value,lower,upper),'qc/lab_value_flags.csv')
out(long %>% group_by(ptid,variable) %>% summarise(n_all=sum(!is.na(value)),n_within_episode=sum(!is.na(value)&within_protocol_episode),.groups='drop'),'qc/lab_observation_counts_by_patient.csv')

coverage<-crossing(ptid=cohort$ptid,target_h=c(0,6,12,18)) %>%
 left_join(ep,by='ptid') %>%
 mutate(still_under_treatment=!is.na(treatment_duration_h)&treatment_duration_h>=target_h) %>%
 rowwise() %>%
 mutate(
  n_observations_exact=sum(l$ptid==ptid & l$within_protocol_episode & abs(l$TIME_h-target_h)<1/3600,na.rm=TRUE),
  n_observations_within_30min=sum(l$ptid==ptid & l$within_protocol_episode & abs(l$TIME_h-target_h)<=.5,na.rm=TRUE),
  n_observations_within_60min=sum(l$ptid==ptid & l$within_protocol_episode & abs(l$TIME_h-target_h)<=1,na.rm=TRUE)
 ) %>% ungroup()
out(coverage,'qc/followup_coverage_by_patient.csv')
out(coverage %>% group_by(target_h) %>% summarise(still_under_treatment=sum(still_under_treatment),with_exact_observation=sum(n_observations_exact>0),with_observation_within_30min=sum(n_observations_within_30min>0),with_observation_within_60min=sum(n_observations_within_60min>0),.groups='drop'),'qc/followup_coverage_summary.csv')
varcoverage<-crossing(variable=c('Osm','Na','Gluc'),target_h=c(0,6,12,18),window_min=c(30,60,90)) %>%
 pmap_dfr(function(variable,target_h,window_min){
  z<-l %>% filter(ptid%in%manuscript_map$ptid,within_protocol_episode,TIME_h<=18,!is.na(.data[[variable]]),abs(TIME_h-target_h)*60<=window_min)
  tibble(variable,target_h,window_min,n_patients=n_distinct(z$ptid))
 })
out(varcoverage,'qc/figure2_coverage_by_variable.csv')

eventqc<-e %>% group_by(ptid,infusion_type) %>% group_modify(function(d,key){
 t<-d %>% filter(!is.na(datetime),!is.na(rate_mLh))
 same<-t %>% group_by(datetime) %>% summarise(n=n(),n_rates=n_distinct(rate_mLh),.groups='drop')
 tibble(
  n_source_rows=nrow(d),n_timed_numeric_events=nrow(t),
  initial_rate=if(nrow(t)) t$rate_mLh[1] else NA_real_,
  first_time_h=safe_min(t$TIME_h),last_time_h=safe_max(t$TIME_h),
  n_zero=sum(t$explicit_zero),n_changes=sum(d$rate_change),
  n_changes_within_episode=sum(d$rate_change&d$within_protocol_episode),
  n_repeats=sum(d$repeated_identical_rate),n_duplicate_timestamps=sum(same$n>1),
  n_conflicting_timestamps=sum(same$n_rates>1),n_negative_rates=sum(t$rate_mLh<0),
  n_NO_annotations=sum(d$infusionrate_mLh=='NO',na.rm=TRUE),
  missing_termination=if(nrow(t)) tail(t$rate_mLh,1)!=0 else NA,
  any_positive_within_episode=any(t$rate_mLh>0&t$within_protocol_episode)
 )
}) %>% ungroup()
out(eventqc,'qc/infusion_events_by_patient.csv')
out(eventqc %>% select(ptid,infusion_type,n_changes,n_changes_within_episode,n_repeats),'qc/infusion_rate_changes_by_patient.csv')
out(eventqc %>% select(ptid,infusion_type,n_zero,missing_termination,n_conflicting_timestamps,n_NO_annotations),'qc/infusion_stop_event_qc.csv')
out(eventqc %>% select(ptid,infusion_type,first_time_h,last_time_h,n_timed_numeric_events),'qc/infusion_followup_qc.csv')

out(map,'qc/cohort_membership.csv')
corrections<-map_dfr(c('infusion','labs','presentation'),function(key){
 read_source(key) %>%
  mutate(source_row=row_number()+1) %>%
  identify() %>%
  filter(source_id!=cohort_map_source_id) %>%
  transmute(
   ptid,source_id,original_source_id=source_id,
   corrected_source_id=cohort_map_source_id,
   manuscript_id,corrected_manuscript_id=manuscript_id,
   source_file=files[[key]],source_row,manuscript_cohort,exclusion_reason,
   reason='manual legacy ID editing error'
  )
})
out(corrections,'qc/id_corrections.csv')
source_labs<-identify(l)
source_events<-identify(e)
out(source_labs,'qc/laboratory_source_records_with_cohort.csv')
out(source_events,'qc/infusion_source_records_with_cohort.csv')
l<-source_labs %>% filter(manuscript_cohort)
e<-source_events %>% filter(manuscript_cohort)
p<-identify(p) %>% filter(manuscript_cohort)
out(l,'derived/dka_ms1_labs_analysis.csv')
out(e,'derived/dka_ms1_infusion_events_analysis.csv')
episodes<-episodes %>% identify()
out(episodes,'qc/treatment_episode_qc.csv')
episodes<-episodes %>% filter(manuscript_cohort)
eventqc<-eventqc %>% left_join(map,by='ptid')
out(eventqc,'qc/infusion_events_by_patient.csv')
eventqc<-eventqc %>%
 filter(manuscript_cohort) %>%
 left_join(episodes %>% select(ptid,treatment_duration_h),by='ptid') %>%
 mutate(
  documented_nonuse=infusion_type=='NaCl3'&n_timed_numeric_events==0&n_source_rows>0,
  nacl_use=case_when(infusion_type!='NaCl3'~NA,any_positive_within_episode~TRUE,documented_nonuse~FALSE,TRUE~NA),
  complete_episode_history=case_when(documented_nonuse~TRUE,n_timed_numeric_events==0~FALSE,TRUE~n_conflicting_timestamps==0&n_negative_rates==0&!missing_termination&first_time_h<=treatment_duration_h),
  history_status=case_when(documented_nonuse~'blank NaCl3 source rows explicitly mean non-use (confirmed by investigator)',complete_episode_history~'ordered documented settings with explicit terminal zero; optional infusion may start after BES',TRUE~'start/termination unresolved or conflicting event history')
 )

# Read the validated treatment-total workbook by its documented sheet cells.
# RAAKADATA contains all 20 cohort PTIDs and the four fluid components. Taul2
# contains the workbook-provided TOTAALINESTEET value for 19 PTIDs.
treatment_raw<-read_excel(
 src(files[['treatment_totals']]),sheet='RAAKADATA',range='A5:AG24',
 col_names=FALSE,.name_repair='minimal'
)
stopifnot(ncol(treatment_raw)==33)
names(treatment_raw)<-paste0('excel_col_',c(LETTERS,paste0('A',LETTERS[1:7])))
numeric_source_columns<-c('excel_col_A','excel_col_B','excel_col_D','excel_col_F','excel_col_G','excel_col_H','excel_col_P')
stopifnot(all(vapply(treatment_raw[numeric_source_columns],is.numeric,logical(1))))

# RAAKADATA column P is labelled "Actrapid-infuusio 1 KY/ml (U)". The
# original values are retained, and only these three investigator-adjudicated
# decimal-place transcription errors are replaced in the analysis variable.
# Private adjudication file contains the exact verified original corrections.
# Do not publish patient identifiers or corrected doses, including pseudonyms.
iv_insulin_corrections <- read_private(
 "iv_insulin_corrections.csv", c("ptid", "iv_insulin_corrected_U"),
 cols(ptid = col_double(), iv_insulin_corrected_U = col_double())
)
stopifnot(
 nrow(iv_insulin_corrections) == 3L,
 !anyDuplicated(iv_insulin_corrections$ptid),
 all(is.finite(iv_insulin_corrections$ptid)),
 all(is.finite(iv_insulin_corrections$iv_insulin_corrected_U)),
 all(iv_insulin_corrections$ptid %in% manuscript_map$ptid)
)
treatment_components<-treatment_raw %>%
 transmute(
  treatment_component_source_row=row_number()+4L,
  workbook_sequence=as.integer(excel_col_A),ptid=as.numeric(excel_col_B),
  total_plasmalyte_administered_mL=excel_col_D,
  total_G50_administered_mL=excel_col_F,
  total_NaCl_0_9_administered_mL=excel_col_G,
  total_NaCl_3_administered_mL=excel_col_H,
  oral_fluids_source_mL=excel_col_M,
  actrapid_injection_100_source=excel_col_N,
  actrapid_0_5_source=excel_col_O,
  actrapid_infusion_1_source=excel_col_P,
  source_note=excel_col_AA,
  source_research_identifier=excel_col_AG
 ) %>%
 left_join(iv_insulin_corrections,by='ptid') %>%
 mutate(
  iv_insulin_source_U=actrapid_infusion_1_source,
  iv_insulin_investigator_corrected=!is.na(iv_insulin_corrected_U),
  iv_insulin_protocol_U=if_else(iv_insulin_investigator_corrected,iv_insulin_corrected_U,iv_insulin_source_U),
  iv_insulin_correction_reason=if_else(
   iv_insulin_investigator_corrected,
   'Investigator-adjudicated decimal-place transcription error in Clinar treatment summary; corrected against documented IV Actrapid administration.',
   NA_character_
  ),
  iv_insulin_value_origin=if_else(
   iv_insulin_investigator_corrected,
   'investigator-adjudicated correction to RAAKADATA column P',
   'original RAAKADATA column P value; not independently source-verified'
  )
 )
stopifnot(
 !anyDuplicated(treatment_components$ptid),
 all(treatment_components$ptid==floor(treatment_components$ptid)),
 setequal(treatment_components$ptid,manuscript_map$ptid),
 all((treatment_components %>% count(ptid) %>% filter(ptid%in%iv_insulin_corrections$ptid))$n==1L),
 setequal(treatment_components$ptid[treatment_components$iv_insulin_investigator_corrected],iv_insulin_corrections$ptid),
 identical(treatment_components$actrapid_infusion_1_source,treatment_components$iv_insulin_source_U),
 all(treatment_components$iv_insulin_protocol_U[match(iv_insulin_corrections$ptid,treatment_components$ptid)]==iv_insulin_corrections$iv_insulin_corrected_U),
 all(is.na(treatment_components$iv_insulin_protocol_U[is.na(treatment_components$iv_insulin_source_U)&!treatment_components$iv_insulin_investigator_corrected]))
)

treatment_summary_raw<-read_excel(
 src(files[['treatment_totals']]),sheet='Taul2',range='B6:N24',
 col_names=FALSE,.name_repair='minimal'
)
stopifnot(ncol(treatment_summary_raw)==13)
names(treatment_summary_raw)<-paste0('excel_col_',LETTERS[2:14])
stopifnot(is.numeric(treatment_summary_raw$excel_col_C),is.numeric(treatment_summary_raw$excel_col_I))
treatment_source_totals<-treatment_summary_raw %>%
 transmute(
  treatment_total_source_row=row_number()+5L,
  ptid=as.numeric(excel_col_C),
  total_fluid_source_mL=excel_col_I
 )
stopifnot(!anyDuplicated(treatment_source_totals$ptid),all(treatment_source_totals$ptid%in%manuscript_map$ptid))

treatment_totals<-treatment_components %>%
 left_join(treatment_source_totals,by='ptid') %>%
 left_join(map,by='ptid') %>%
 mutate(
  all_total_fluid_components_available=!is.na(total_plasmalyte_administered_mL)&!is.na(total_G50_administered_mL)&!is.na(total_NaCl_0_9_administered_mL)&!is.na(total_NaCl_3_administered_mL),
  total_fluid_component_sum_mL=if_else(all_total_fluid_components_available,total_plasmalyte_administered_mL+total_G50_administered_mL+total_NaCl_0_9_administered_mL+total_NaCl_3_administered_mL,NA_real_),
  total_fluid_difference_mL=total_fluid_source_mL-total_fluid_component_sum_mL,
  total_fluid_reconciliation=case_when(
   !is.na(total_fluid_source_mL)&all_total_fluid_components_available&abs(total_fluid_difference_mL)<=1e-6~'workbook total agrees with four-component definition',
   !is.na(total_fluid_source_mL)&all_total_fluid_components_available~'DISCREPANCY: workbook total retained; four-component sum differs',
   is.na(total_fluid_source_mL)&all_total_fluid_components_available~'workbook total missing; total derived from investigator-defined four-component sum',
   TRUE~'unresolved: one or more required fluid components missing'
  ),
  total_fluid_administered_mL=case_when(
   !is.na(total_fluid_source_mL)~total_fluid_source_mL,
   all_total_fluid_components_available~total_fluid_component_sum_mL,
   TRUE~NA_real_
  ),
  total_fluid_value_origin=case_when(
   !is.na(total_fluid_source_mL)~'workbook-provided TOTAALINESTEET',
   all_total_fluid_components_available~'investigator-defined sum of Plasma-Lyte, G50, NaCl 0.9%, and NaCl 3%',
   TRUE~'unavailable'
  )
 )
out(treatment_totals,'qc/treatment_total_source_reconciliation.csv')

# Investigator-confirmed protocol events. outside_pump_rate_data is technical
# provenance only and does not imply a deviation from protocol.
# Three verified records are read from a private file rather than embedded.
manual <- read_private(
 "protocol_boluses.csv", c("ptid", "event_type", "volume_mL"),
 cols(ptid = col_double(), event_type = col_character(), volume_mL = col_double())
)
stopifnot(nrow(manual) == 3L, all(manual$ptid %in% manuscript_map$ptid),
 all(is.finite(manual$volume_mL)), all(manual$volume_mL > 0),
 all(manual$event_type %in% c("initial_protocol_defined_plasmalyte_bolus",
                             "additional_protocol_defined_plasmalyte_bolus")))
manual <- manual %>%
 mutate(
  outside_pump_rate_data = TRUE,
  included_in_supplied_plasmalyte_total = TRUE,
  plasmalyte_total_inclusion_status = 'investigator-confirmed included in supplied Total Plasma-Lyte administered; no addition or subtraction',
  comment = 'Investigator-confirmed protocol-defined Plasma-Lyte bolus outside pump event data',
  provenance = 'Investigator-confirmed protocol-defined Plasma-Lyte bolus record; already included in supplied Plasma-Lyte total'
 ) %>% left_join(map, by = 'ptid')
out(manual,'derived/documented_protocol_defined_plasmalyte_boluses.csv')

bolus_by_patient<-manual %>%
 group_by(ptid) %>%
 summarise(
  documented_protocol_defined_plasmalyte_bolus_events=n(),
  documented_protocol_defined_plasmalyte_bolus_mL=sum(volume_mL),
  all_documented_boluses_included_in_supplied_plasmalyte_total=all(included_in_supplied_plasmalyte_total),
  .groups='drop'
 )

# This investigator-confirmed Ringer administration preceded protocol TIME=0.
# It is retained as patient-level provenance and is not a component of any
# protocol-fluid total.
pre_protocol_fluids <- read_private(
 "pre_protocol_fluids.csv", c("ptid", "pre_protocol_fluid", "pre_protocol_fluid_volume_mL"),
 cols(ptid = col_double(), pre_protocol_fluid = col_character(),
      pre_protocol_fluid_volume_mL = col_double())
)
stopifnot(nrow(pre_protocol_fluids) == 1L,
 !anyDuplicated(pre_protocol_fluids$ptid),
 all(pre_protocol_fluids$ptid %in% manuscript_map$ptid),
 all(is.finite(pre_protocol_fluids$pre_protocol_fluid_volume_mL)),
 all(pre_protocol_fluids$pre_protocol_fluid_volume_mL > 0))
pre_protocol_fluids <- pre_protocol_fluids %>% mutate(
 pre_protocol_fluid_timing = 'before protocol TIME=0; exact clock time not documented',
 pre_protocol_fluid_classification = 'confirmed pre-protocol fluid',
 pre_protocol_fluid_source = 'investigator-confirmed interpretation of the documented treatment record'
)
clinical_status<-eventqc %>%
 filter(infusion_type=='NaCl3',documented_nonuse) %>%
 transmute(ptid,NaCl3_use=FALSE,provenance='Updated infusion source: blank NaCl3 rows mean non-use, confirmed by investigator in task',source_type='current source encoding plus investigator confirmation')
out(clinical_status,'derived/clinical_infusion_status_confirmations.csv')
eventqc<-eventqc %>%
 mutate(clinically_confirmed_nonuse=infusion_type=='NaCl3' & ptid%in%clinical_status$ptid[!clinical_status$NaCl3_use])

treatment_totals<-treatment_totals %>%
 left_join(eventqc %>% filter(infusion_type=='NaCl3') %>% select(ptid,NaCl3_use=nacl_use),by='ptid') %>%
 left_join(bolus_by_patient,by='ptid') %>%
 left_join(pre_protocol_fluids,by='ptid') %>%
 mutate(
  NaCl3_use_from_total=case_when(total_NaCl_3_administered_mL>0~TRUE,total_NaCl_3_administered_mL==0~FALSE,TRUE~NA),
  NaCl3_use_reconciliation=case_when(
   is.na(NaCl3_use)|is.na(NaCl3_use_from_total)~'unresolved: categorical use or source total unavailable',
   NaCl3_use==NaCl3_use_from_total~'categorical use agrees with treatment-total amount',
   TRUE~'DISCREPANCY: categorical use and treatment-total amount disagree'
  ),
  documented_protocol_defined_plasmalyte_bolus_events=replace_na(documented_protocol_defined_plasmalyte_bolus_events,0L),
  documented_protocol_defined_plasmalyte_bolus=documented_protocol_defined_plasmalyte_bolus_events>0,
  plasmalyte_total_bolus_inclusion_status=if_else(
   documented_protocol_defined_plasmalyte_bolus,
   'investigator-confirmed: all documented Plasma-Lyte boluses are already included in the supplied Plasma-Lyte total; no bolus volume added or subtracted',
   'no separately documented protocol-defined bolus record to reconcile'
  ),
  diuresis_replacement_used=NA,
  total_diuresis_replacement_mL=NA_real_,
  diuresis_replacement_status='not separately quantifiable retrospectively: urine-output-related adjustments are included in the supplied Plasma-Lyte total; no patient-specific replacement amount or use category is derived'
 )
stopifnot(
 setequal(treatment_totals$ptid[!is.na(treatment_totals$pre_protocol_fluid_volume_mL)], pre_protocol_fluids$ptid),
 all(treatment_totals$pre_protocol_fluid_volume_mL[match(pre_protocol_fluids$ptid, treatment_totals$ptid)] == pre_protocol_fluids$pre_protocol_fluid_volume_mL),
 all(treatment_totals$total_fluid_component_sum_mL[treatment_totals$all_total_fluid_components_available]==
  with(treatment_totals[treatment_totals$all_total_fluid_components_available,],total_plasmalyte_administered_mL+total_G50_administered_mL+total_NaCl_0_9_administered_mL+total_NaCl_3_administered_mL)),
 all(treatment_totals$all_documented_boluses_included_in_supplied_plasmalyte_total[treatment_totals$documented_protocol_defined_plasmalyte_bolus]%in%TRUE),
 all(is.na(treatment_totals$diuresis_replacement_used)),
 all(is.na(treatment_totals$total_diuresis_replacement_mL))
)
out(treatment_totals,'qc/treatment_total_source_reconciliation.csv')
out(treatment_totals,'derived/patient_treatment_totals.csv')

stopifnot(
 all(abs(l$Osm_diff[!is.na(l$Osm_diff)])<1e-8),
 all(abs(p[['P-osmolality (mosm/l)']]-(2*p[['P-sodium (mmol/l)']]+p[['P-glucose (mmol/l)']]))<1e-8)
)

h<-read_excel(src(files['historical']),sheet=1) %>%
 transmute(
  ptid=suppressWarnings(as.numeric(.data[['Pt nro']])),
  sex_recorded=Sukupuoli,
  severity_recorded=.data[['Ketoasidoosin vakavuusaste']],
  historical_age_months=.data[['IKÄ (kk)']],
  historical_weight_kg=.data[['Paino (Kg)']]
 ) %>%
 filter(!is.na(ptid),!is.na(historical_age_months)|!is.na(historical_weight_kg)|!is.na(severity_recorded))
stopifnot(!anyDuplicated(h$ptid))
sexqc<-map %>%
 left_join(h %>% select(ptid,sex_recorded),by='ptid') %>%
 mutate(
  primary_source=files['historical'],primary_column='Sukupuoli',
  second_source=files['presentation'],second_source_sex=NA_character_,
  crosscheck_result='NOT CONFIRMABLE: presentation workbook has no sex field; recorded value retained'
 )
out(sexqc,'qc/sex_source_crosscheck.csv')
note(c(
 '# Sex source cross-check',
 'The historical demographic workbook contains Sukupuoli. The second demographic/presentation source contains age and weight but no sex variable. Independent sex agreement therefore cannot be asserted.',
 'Recorded source labels are retained without alteration for the explicitly defined manuscript cohort. No inference is made from names or other attributes.'
),'qc/sex_source_crosscheck.md')

saveRDS(list(
 labs=l,events=e,presentation=p,historical_demographics=h,
 cohort=manuscript_map,source_cohort=map,episodes=episodes,eventqc=eventqc,
 manual=manual,treatment_totals=treatment_totals
),file.path(root,'derived/analysis_objects.rds'))

# Add cohort membership to patient-level general QC while preserving all source rows.
for(f in c('osmolality_comparison.csv','lab_value_flags.csv','infusion_events_before_BES_start.csv','subject_inventory.csv','id_ptid_crosswalk.csv','osmolality_discrepancy_summary.csv','lab_observation_counts_by_patient.csv','followup_coverage_by_patient.csv','infusion_rate_changes_by_patient.csv','infusion_stop_event_qc.csv','infusion_followup_qc.csv')) {
 if (!file.exists(file.path(root, 'qc', f))) next # Optional audit files are not needed to build analysis objects.
 d<-read_csv(file.path(root,'qc',f),col_types=cols(ptid=col_double()),show_col_types=FALSE)
 if(!'manuscript_cohort'%in%names(d)) d<-d %>% left_join(map,by='ptid')
 out(d,paste0('qc/',f))
}
