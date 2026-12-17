# Figure S2: baseline and nearest measured pH/bicarbonate at 6 and 12 h.
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")
a<-load_analysis()

baseline<-a$presentation %>%
 transmute(
  ptid,source_id,manuscript_id,
  ph=.data[['P-pH']],
  hco3=.data[['P-bicarbonate (mmol/l)']]
 ) %>%
 pivot_longer(c(ph,hco3),names_to='variable',values_to='value') %>%
 mutate(
  target_h=0,
  source_file=files['presentation'],
  source_row=match(ptid,read_source('presentation')$ptid)+1L,
  selected_TIME_h=NA_real_,offset_min=NA_real_,tie=FALSE,n_equidistant=0L,
  selection=if_else(is.na(value),'unavailable in presentation source','presentation value; not assigned an invented sampling time')
 )

baseline_qc<-baseline %>%
 mutate(
  source_column=case_when(variable=='ph'~'P-pH',variable=='hco3'~'P-bicarbonate (mmol/l)'),
  lower=case_when(variable=='ph'~6.5,variable=='hco3'~0),
  upper=case_when(variable=='ph'~7.8,variable=='hco3'~50),
  source_value_available=!is.na(value),
  numeric_range_qc=if_else(is.na(value),NA,value>=lower&value<=upper)
 )
out(baseline_qc,'qc/figureS2_presentation_baseline_qc.csv')
stopifnot(!any(baseline_qc$numeric_range_qc==FALSE,na.rm=TRUE))

design<-crossing(ptid=a$cohort$ptid,variable=c('ph','hco3'),target_h=c(6,12))
matches<-pmap_dfr(design,function(ptid,variable,target_h){
 d<-a$labs %>%
  filter(.data$ptid==.env$ptid,within_protocol_episode,!is.na(.data[[variable]])) %>%
  mutate(distance_min=abs(TIME_h-target_h)*60) %>%
  filter(distance_min<=60+1e-8) %>%
  arrange(distance_min,TIME_h,source_row)
 z<-tibble(ptid,manuscript_id=a$cohort$manuscript_id[a$cohort$ptid==ptid],variable,target_h,source_file=files['labs'])
 if(!nrow(d)) return(z %>% mutate(source_id=NA_real_,source_row=NA_integer_,selected_TIME_h=NA_real_,offset_min=NA_real_,value=NA_real_,n_equidistant=0L,tie=FALSE,selection='no eligible observation within ±60 min'))
 ntie<-sum(abs(d$distance_min-d$distance_min[1])<1e-8)
 z %>% mutate(source_id=d$source_id[1],source_row=d$source_row[1],selected_TIME_h=d$TIME_h[1],offset_min=(d$TIME_h[1]-target_h)*60,value=d[[variable]][1],n_equidistant=ntie,tie=ntie>1,selection='nearest within protocol ±60 min; ties earlier timestamp then source row')
})
s2<-bind_rows(baseline,matches) %>%
 mutate(manuscript_cohort=TRUE) %>%
 arrange(variable,ptid,target_h)
out(s2,'qc/figureS2_timepoint_matching_final.csv')
out(s2,'derived/figureS2_plot_data.csv')
ns<-s2 %>%
 group_by(variable,target_h) %>%
 group_modify(~bind_cols(summary_num(.x$value),tibble(n_ties=sum(.x$tie)))) %>%
 ungroup()
out(ns,'outputs/figureS2_matched_n_and_summary.csv')

theme_s2<-theme_classic(base_size=14)+
 theme(
  axis.line=element_line(color='black',linewidth=.55),
  axis.ticks=element_line(color='black',linewidth=.45),
  axis.text=element_text(color='black',size=12),
  axis.title=element_text(color='black',size=13),
  plot.title=element_text(face='bold',hjust=0,size=14,margin=margin(b=7)),
  panel.grid=element_blank(),panel.border=element_blank(),legend.position='none',
  plot.margin=margin(7,10,7,10)
 )
make_s2_panel<-function(variable,panel_title){
 d<-s2 %>% filter(.data$variable==.env$variable) %>% mutate(timepoint=factor(target_h,levels=c(0,6,12)))
 ggplot(d,aes(timepoint,value))+
  geom_boxplot(width=.5,outlier.shape=NA,na.rm=TRUE,color='grey20',fill='#E69F00',linewidth=.65)+
  geom_point(position=position_jitter(width=.075,height=0,seed=1),size=2.2,shape=21,stroke=.7,color='grey30',na.rm=TRUE)+
  scale_x_discrete(drop=FALSE)+
  labs(title=panel_title,x='Presentation / time from first BES event (h)',y=NULL)+
  theme_s2
}
p_ph<-make_s2_panel('ph','A. pH')
p_hco3<-make_s2_panel('hco3','B. Bicarbonate (mmol/L)')
figure_s2<-cowplot::plot_grid(p_ph,p_hco3,nrow=1,align='h',axis='tb')
save_plot(figure_s2,'FigureS2_acid_base_final',12,4.8)
note(c(
 '# Final Figure S2 matching',
 'Presentation pH and bicarbonate define 0 h. At 6 and 12 h, the nearest nonmissing within-episode observation within ±60 min is selected; ties are resolved by earlier timestamp and then source row, and all ties are flagged. One row is retained per patient, variable, and target, including missing values. No imputation, interpolation, or inferential tests are used.'
),'qc/figureS2_method.md')
