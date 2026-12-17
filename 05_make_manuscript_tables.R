# Tables 1 and 2: descriptive cohort and treatment summaries from the analysis objects.
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")
a<-load_analysis()
p<-a$presentation
h<-a$historical_demographics
cohort_n<-nrow(a$cohort)

# Reconstruct the BSA used for protocol dosing from the FIRST recorded BES
# setting (280 mL/m2/h in phase 1). Do not use a later positive setting.
bsa<-a$events %>%
 filter(infusion_type=='BES',!is.na(datetime)) %>%
 arrange(ptid,datetime,source_row) %>%
 group_by(ptid) %>%
 slice_head(n=1) %>%
 ungroup() %>%
 transmute(ptid,first_BES_rate_mLh=rate_mLh,BSA_m2=rate_mLh/280)
stopifnot(
 nrow(bsa)==cohort_n,
 !anyDuplicated(bsa$ptid),
 setequal(bsa$ptid,a$cohort$ptid),
 all(is.finite(bsa$BSA_m2) & bsa$BSA_m2>0)
)
stopifnot(
 cohort_n==20,
 setequal(a$cohort$manuscript_id,20:39),
 n_distinct(a$cohort$manuscript_id)==20,
 n_distinct(a$cohort$ptid)==20
)

num_summary<-function(d,vars) map_dfr(vars,function(v){
 z<-summary_num(d[[v]])
 z %>% transmute(
  variable=v,category=NA_character_,available_n=n,
  summary=if(n) sprintf('%.2f [%.2f, %.2f]; range %.2f–%.2f',median,Q1,Q3,minimum,maximum) else 'unavailable'
 )
})
cat_summary<-function(d,v,label=v){
 x<-d[[v]]
 available_n<-sum(!is.na(x))
 if(!available_n) return(tibble(variable=v,display_label=label,category='yes',available_n=0L,yes_n=NA_integer_,summary='unavailable'))
 yes_n<-sum(x,na.rm=TRUE)
 tibble(
  variable=v,display_label=label,category='yes',available_n=available_n,yes_n=yes_n,
  summary=sprintf('%d (%.1f%%)',yes_n,100*yes_n/available_n)
 )
}

# Table 1. Characteristics of the initial implementation cohort.
t1<-p %>%
 transmute(
  ptid,source_id,manuscript_id,manuscript_cohort,
  age_years=.data[['Age (y)']],weight_kg=.data[['Weight (kg)']],
  glucose_mmol_L=.data[['P-glucose (mmol/l)']],
  sodium_mmol_L=.data[['P-sodium (mmol/l)']],
  effective_osmolality=.data[['P-osmolality (mosm/l)']],
  bicarbonate_mmol_L=.data[['P-bicarbonate (mmol/l)']],
  ph=.data[['P-pH']]
 ) %>%
 left_join(h %>% select(ptid,sex_recorded,severity_recorded),by='ptid') %>%
 left_join(a$episodes %>% select(ptid,treatment_duration_h),by='ptid')
out(t1,'derived/table1_patient_characteristics.csv')

t1_labels<-c(
 age_years='Age, years',weight_kg='Weight, kg',
 glucose_mmol_L='Plasma glucose at presentation, mmol/L',
 sodium_mmol_L='Plasma sodium at presentation, mmol/L',
 effective_osmolality='Effective plasma osmolality at presentation, mOsm/L',
 bicarbonate_mmol_L='Bicarbonate at presentation, mmol/L',
 ph='pH at presentation',
 treatment_duration_h='Treatment duration, h'
)
t1num<-num_summary(t1,names(t1_labels)) %>% mutate(display_label=unname(t1_labels[variable]))
t1cat<-map_dfr(c('sex_recorded','severity_recorded'),function(v){
 available_n<-sum(!is.na(t1[[v]]))
 if(!available_n) return(tibble(variable=v,category=NA_character_,available_n=0L,summary='unavailable'))
 t1 %>%
  filter(!is.na(.data[[v]])) %>%
  count(category=.data[[v]],name='n') %>%
  transmute(variable=v,category,available_n=available_n,summary=sprintf('%d (%.1f%%)',n,100*n/available_n))
}) %>%
 mutate(display_label=case_when(variable=='sex_recorded'~'Recorded sex',variable=='severity_recorded'~'Recorded DKA severity'))
out(
 bind_rows(t1num,t1cat) %>% mutate(cohort_n=cohort_n,missing_n=cohort_n-available_n),
 'outputs/table1_patient_characteristics.csv'
)

# Table 2. Protocol implementation and treatment characteristics.
eq<-a$eventqc
tt<-a$treatment_totals
t2<-a$cohort %>%
 select(ptid,manuscript_id,manuscript_cohort) %>%
  left_join(a$episodes %>% select(ptid,treatment_duration_h),by='ptid') %>%
  left_join(p %>% transmute(ptid,weight_kg=.data[['Weight (kg)']]),by='ptid') %>%
  left_join(bsa,by='ptid') %>%
  left_join(
  tt %>% select(
   ptid,total_plasmalyte_administered_mL,total_fluid_administered_mL,
   total_fluid_source_mL,total_fluid_component_sum_mL,total_fluid_difference_mL,
   total_fluid_reconciliation,total_fluid_value_origin,
   iv_insulin_source_U,iv_insulin_corrected_U,iv_insulin_protocol_U,
   iv_insulin_investigator_corrected,iv_insulin_correction_reason,iv_insulin_value_origin,
   NaCl3_use,total_NaCl_3_administered_mL,NaCl3_use_from_total,NaCl3_use_reconciliation,
   diuresis_replacement_used,total_diuresis_replacement_mL,diuresis_replacement_status,
   documented_protocol_defined_plasmalyte_bolus,
   documented_protocol_defined_plasmalyte_bolus_events,
   documented_protocol_defined_plasmalyte_bolus_mL,
   plasmalyte_total_bolus_inclusion_status
  ),
  by='ptid'
 )

g50_changes<-eq %>%
 filter(infusion_type=='G50') %>%
 transmute(
  ptid,
  documented_G50_rate_changes=case_when(
   n_timed_numeric_events==0~NA_real_,
   TRUE~as.numeric(n_changes_within_episode)
  )
 )
t2<-t2 %>%
 left_join(g50_changes,by='ptid') %>%
 mutate(
  total_NaCl_3_among_recipients_mL=case_when(NaCl3_use%in%TRUE~total_NaCl_3_administered_mL,TRUE~NA_real_),
   total_plasmalyte_administered_mL_m2=total_plasmalyte_administered_mL/BSA_m2,
   total_fluid_administered_mL_m2=total_fluid_administered_mL/BSA_m2,
   ## This is the original supplied script definition (BES duration).
   ## Verify against the final manuscript/table before release; do not silently substitute insulin-specific duration.
   iv_insulin_IU_kg_h=iv_insulin_protocol_U/(weight_kg*treatment_duration_h),
   total_NaCl_3_among_recipients_mL_m2=total_NaCl_3_among_recipients_mL/BSA_m2
 )
out(t2,'derived/table2_implementation_characteristics.csv')

t2_continuous<-tibble::tribble(
 ~variable,~display_label,~qualification,
  'total_plasmalyte_administered_mL_m2','Total Plasma-Lyte administered, mL/m²','recorded total divided by BSA reconstructed from first BES rate / 280; original mL amount retained',
 'total_fluid_administered_mL_m2','Total protocol fluid administered, mL/m²','recorded protocol fluid total divided by reconstructed BSA; original mL amount and source origin retained',
 'iv_insulin_IU_kg_h','IV insulin during protocol treatment, IU/kg/h','recorded protocol IV insulin amount divided by presentation weight and BES treatment duration; mean over the BES-defined episode',
 'total_NaCl_3_among_recipients_mL_m2','Total 3% NaCl administered among recipients, mL/m²','recorded amount divided by reconstructed BSA, summarized among NaCl3 recipients only',
 'documented_G50_rate_changes','Documented G50 rate changes','initial setting excluded; unequal consecutive settings counted; stopping change included; repeated identical settings ignored'
)
t2_categorical<-tibble::tribble(
 ~variable,~display_label,~qualification,
 'NaCl3_use','3% NaCl used, n (%)','whole-cohort documented use/non-use descriptor from infusion event history',
 'documented_protocol_defined_plasmalyte_bolus','Documented protocol-defined Plasma-Lyte bolus, n (%)','documentation indicator from investigator-confirmed protocol-event records'
)
t2num<-map_dfr(seq_len(nrow(t2_continuous)),function(i){
 v<-t2_continuous$variable[i]
 num_summary(t2,v) %>%
  mutate(display_label=t2_continuous$display_label[i],qualification=t2_continuous$qualification[i])
})
t2cat<-map_dfr(seq_len(nrow(t2_categorical)),function(i){
 cat_summary(t2,t2_categorical$variable[i],t2_categorical$display_label[i]) %>%
  mutate(qualification=t2_categorical$qualification[i])
})
t2_order<-c(
 'total_plasmalyte_administered_mL_m2','total_fluid_administered_mL_m2',
 'iv_insulin_IU_kg_h',
 'NaCl3_use','total_NaCl_3_among_recipients_mL_m2','documented_G50_rate_changes',
 'documented_protocol_defined_plasmalyte_bolus'
)
table2_summary<-bind_rows(t2num,t2cat) %>%
 mutate(
  row_order=match(variable,t2_order),
  cohort_n=cohort_n,
  missing_n=cohort_n-available_n
 ) %>%
 arrange(row_order)
out(table2_summary,'outputs/table2_implementation_characteristics.csv')

provenance<-tibble::tribble(
 ~variable,~display_label,~source_file,~source_columns,~calculation_definition,~qualification,~provenance_status,
 'total_plasmalyte_administered_mL_m2','Total Plasma-Lyte administered, mL/m²','treatment_totals.xlsx; infusion_rates.xlsx','RAAKADATA!D; first BES rate','Total Plasma-Lyte mL / (first BES rate mL/h / 280 mL/m²/h).','Original inclusive Plasma-Lyte amount retained; no boluses added. BSA reconstructed from the protocol initial phase.','derived from recorded amount and initial BES rate',
 'total_fluid_administered_mL_m2','Total protocol fluid administered, mL/m²','treatment_totals.xlsx; infusion_rates.xlsx','Taul2!I; RAAKADATA!D,F,G,H; first BES rate','Protocol fluid total mL / reconstructed BSA. Original total definition and fallback remain unchanged.','Source total and component reconciliation retained; pre-protocol Ringer excluded.','derived from retained treatment total and initial BES rate',
 'iv_insulin_IU_kg_h','IV insulin during protocol treatment, IU/kg/h','treatment_totals.xlsx; presentation_labs.xlsx; infusion_rates.xlsx','RAAKADATA!P; Weight (kg); BES timestamps','IV insulin protocol U / [presentation weight kg × BES treatment duration h].','Mean administered insulin rate over BES-defined treatment episode; source amount and three investigator-adjudicated corrections retained.','derived from recorded dose, weight and duration',
 'NaCl3_use','3% NaCl used, n (%)',files['infusion'],'infusion; infusionrate_mLh; datetime','Yes for a positive within-episode NaCl3 rate; no for a blank NaCl3 history whose non-use semantics were investigator-confirmed.','Compared with independently supplied total 3% NaCl amount.','derived categorical use variable',
 'total_NaCl_3_among_recipients_mL_m2','Total 3% NaCl administered among recipients, mL/m²','treatment_totals.xlsx; infusion_rates.xlsx','RAAKADATA!H; first BES rate','Recorded 3% NaCl mL / reconstructed BSA among recipients only.','Non-recipients excluded; original mL amounts retained.','derived from recorded amount and initial BES rate',
 'documented_G50_rate_changes','Documented G50 rate changes',files['infusion'],'datetime; infusion; infusionrate_mLh','Number of unequal consecutive documented numeric settings whose later event is within the treatment episode; initial setting excluded, zero-stop changes included, repeats ignored.','Count describes documented rate changes, not every clinical decision.','documented rate-change count',
 'documented_protocol_defined_plasmalyte_bolus','Documented protocol-defined Plasma-Lyte bolus, n (%)','derived/documented_protocol_defined_plasmalyte_boluses.csv','ptid; event_type; volume_mL; provenance; outside_pump_rate_data','Yes when an investigator-confirmed protocol-defined Plasma-Lyte bolus record is present.','Absence means no documented event record, not proof that no clinical bolus occurred.','protocol-defined bolus record'
)
provenance<-provenance %>%
 mutate(
  availability_n=vapply(variable,function(v) sum(!is.na(t2[[v]])),integer(1)),
  corrected_n=if_else(variable=='iv_insulin_IU_kg_h',sum(t2$iv_insulin_investigator_corrected,na.rm=TRUE),0L),
  cohort_n=cohort_n,
  missing_n=cohort_n-availability_n
 )
out(provenance,'qc/table2_variable_provenance.csv')
out(provenance,'derived/table2_variable_availability.csv')

note(c(
 '# Final tables',
 paste0('Table 1. Characteristics of the initial implementation cohort: manuscript IDs 20–39 (n=',cohort_n,'). Continuous variables use median [Q1–Q3] and range; categorical variables retain source labels and use their actual available n.'),
 'Table 1 includes age, weight, presentation plasma glucose, plasma sodium, effective plasma osmolality, bicarbonate, pH, recorded sex, recorded DKA severity, and BES-defined treatment duration in hours. BE and OHBut are not included.',
 'Table 2. Protocol implementation and treatment characteristics: BSA-normalized Plasma-Lyte and total protocol-fluid amounts (mL/m²), mean IV insulin during the BES-defined treatment episode (IU/kg/h), categorical 3% NaCl use, BSA-normalized 3% NaCl amount among recipients (mL/m²), documented G50 rate changes, and the documented protocol-defined Plasma-Lyte bolus indicator. Old BES/NaCl3 rate-count, laboratory-observation, and separate urine-output-replacement rows are not manuscript rows.',
 'The supplied Plasma-Lyte total already includes all documented Plasma-Lyte administration, including the three protocol-defined bolus records and adjustments for urine output and fluid balance; no bolus amount is added or subtracted.',
 'The initial Plasma-Lyte rate is the protocol-defined rehydration estimate and may subsequently be adjusted for clinical condition, urine output, fluid balance, and biochemical response. Fluid attributable specifically to urine-output replacement cannot be separately quantified retrospectively and is not derived.',
 'Investigator-confirmed pre-protocol Ringer fluid is retained in private provenance and excluded from the four-component protocol-fluid total.',
 'BSA (m²) is reconstructed as the first documented BES rate (mL/h) divided by the protocol first-phase rate 280 mL/m²/h. This reconstructs the dosing BSA, not an independently measured anthropometric BSA.',
 'The reported IV insulin IU/kg/h is the total protocol IV insulin U divided by presentation weight (kg) and the BES-defined treatment duration (h); it is a treatment-episode mean, not an instantaneous infusion rate.',
 'IV insulin is read from RAAKADATA column P (Actrapid-infuusio 1 KY/ml (U)); original values are retained, and only the verified records in the private correction file receive investigator-adjudicated corrections.'
),'qc/table_methods.md')
