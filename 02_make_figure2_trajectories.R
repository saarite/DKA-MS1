# Figure 2: individual trajectories and patient-weighted natural spline fits (0–18 h).
# All input and output data stay in DKA_MS1_ROOT, outside the public repository.
source("common.R")
a<-load_analysis()

# Presentation values are the authoritative clinical baseline at TIME_h = 0.
# A serial value within one minute of that origin is omitted for the same
# patient-variable when a presentation value exists, so baseline measurements
# are not counted twice. Serial values otherwise retain their observed times.
presentation_source<-read_source('presentation')
baseline<-a$presentation %>%
  transmute(
    ptid,source_id,manuscript_id,
    source_row=match(ptid,presentation_source$ptid)+1L,
    Osm=.data[['P-osmolality (mosm/l)']],
    Na=.data[['P-sodium (mmol/l)']],
    Gluc=.data[['P-glucose (mmol/l)']]
  ) %>%
  pivot_longer(c(Osm,Na,Gluc),names_to='variable',values_to='value') %>%
  mutate(
    TIME_h=0,
    observation_source='presentation',
    source_file=files['presentation']
  )

baseline_available<-baseline %>%
  transmute(ptid,variable,presentation_value_available=!is.na(value))

serial<-a$labs %>%
  filter(within_protocol_episode,TIME_h>=0,TIME_h<=18) %>%
  pivot_longer(c(Osm,Na,Gluc),names_to='variable',values_to='value') %>%
  left_join(baseline_available,by=c('ptid','variable')) %>%
  filter(!(presentation_value_available & abs(TIME_h)<=1/60)) %>%
  transmute(
    ptid,source_id,manuscript_id,source_row,TIME_h,variable,value,
    observation_source='serial_lab',source_file=files['labs']
  )

f2<-bind_rows(baseline,serial) %>%
  mutate(manuscript_cohort=TRUE) %>%
  arrange(variable,ptid,TIME_h,observation_source,source_row)
out(f2,'derived/figure2_plot_data.csv')

# Each patient contributes total weight 1 within each variable, irrespective
# of the number of laboratory observations available for that patient.
fit_data<-f2 %>%
  filter(!is.na(value),TIME_h>=0,TIME_h<=18) %>%
  group_by(variable,ptid) %>%
  mutate(patient_weight=1/n()) %>%
  ungroup()

smooth_data<-fit_data %>%
  group_split(variable,.keep=TRUE) %>%
  map_dfr(function(d){
    grid<-tibble(TIME_h=seq(0,18,length.out=361))
    model<-lm(value~splines::ns(TIME_h,df=3),data=d,weights=patient_weight)
    grid %>% mutate(variable=d$variable[1],fitted_value=as.numeric(predict(model,newdata=grid)))
  })

# Contribution is defined by an observed value within +/-60 minutes of the
# displayed time. At 0 h, the presentation value is the eligible baseline.
contribution<-crossing(variable=c('Osm','Na','Gluc'),target_h=c(0,6,12,18)) %>%
  left_join(
    a$episodes %>%
      transmute(ptid,treatment_duration_h) %>%
      crossing(variable=c('Osm','Na','Gluc'),target_h=c(0,6,12,18)) %>%
      group_by(variable,target_h) %>%
      summarise(number_still_under_protocol_treatment=sum(treatment_duration_h>=target_h,na.rm=TRUE),.groups='drop'),
    by=c('variable','target_h')
  ) %>%
  rowwise() %>%
  mutate(number_contributing_observations=n_distinct(f2$ptid[
    f2$variable==variable & !is.na(f2$value) & abs(f2$TIME_h-target_h)<=1
  ])) %>%
  ungroup()
out(contribution,'outputs/figure2_contributing_n.csv')

theme_trajectory<-theme_classic(base_size=15)+
  theme(
    axis.line=element_line(color='black',linewidth=.55),
    axis.ticks=element_line(color='black',linewidth=.45),
    axis.text=element_text(color='black',size=12),
    axis.title=element_text(color='black',size=13),
    plot.title=element_text(face='bold',hjust=0,size=14,margin=margin(b=7)),
    panel.grid=element_blank(),
    panel.border=element_blank(),
    legend.position='none',
    plot.margin=margin(7,10,7,10)
  )

make_trajectory_panel<-function(variable,panel_title,y_range,y_breaks){
  d<-fit_data %>% filter(.data$variable==.env$variable)
  s<-smooth_data %>% filter(.data$variable==.env$variable)
  ggplot(d,aes(TIME_h,value,group=ptid))+
    geom_line(color='grey72',linewidth=.42,na.rm=TRUE)+
    geom_line(data=s,aes(TIME_h,fitted_value),inherit.aes=FALSE,color='#0072B2',linewidth=1.15)+
    scale_x_continuous(breaks=seq(0,18,3),expand=expansion(mult=c(0,.01)))+
    scale_y_continuous(breaks=y_breaks)+
    coord_cartesian(xlim=c(0,18),ylim=y_range,expand=FALSE)+
    labs(title=panel_title,x='Time from first BES event (h)',y=NULL)+
    theme_trajectory
}

p_osm<-make_trajectory_panel('Osm','A. Effective plasma osmolality (mOsm/L)',c(250,350),seq(250,350,20))
p_na<-make_trajectory_panel('Na','B. P-Na (mmol/L)',c(120,165),seq(120,160,10))
# The current presentation data include glucose above 35 mmol/L; 0-45 keeps
# those observations visible while retaining a clinically interpretable axis.
p_gluc<-make_trajectory_panel('Gluc','C. P-Glucose (mmol/L)',c(0,45),seq(0,40,10))

figure2<-cowplot::plot_grid(p_osm,p_na,p_gluc,ncol=1,align='v',axis='lr')
save_plot(figure2,'Figure2_trajectories_final',7.5,14)

ggsave(
  filename = "Figure2_trajectories_final.eps",
  path = file.path(root, "figures"),
  plot = figure2,
  device = grDevices::cairo_ps,
  width = 7.5,
  height = 14,
  units = "in",
  onefile = FALSE,
  fallback_resolution = 1200
)
