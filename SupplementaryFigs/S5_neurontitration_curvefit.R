library(ggplot2)
library(dplyr)
library(tidyr)
library(svglite)
library(drc)

titrationfxnfixedhills<-function(dat, minconc=0.1) {
  mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.4(fixed = c(-1, 0, NA, NA)) )
  summary(mycurve)
  maxconc <- max(dat$conc_um, na.rm=TRUE)
  newdata<- expand.grid(conc_um=exp(seq(log(minconc/2), log(maxconc*2), length=maxconc*2)))
  pm <- predict(mycurve, newdata, interval = "confidence")
  newdata$p <- pm[,1]
  newdata$pmin <- pm[,2]
  newdata$pmax <- pm[,3]
  return(list(newdata, mycurve))
}


dat=read.csv('250108_neurontitrationcomb.csv')
dat=dplyr::filter(dat, Dye=="JF635")


dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(dff_new_mip), stdev= sd(dff_new_mip)) ###just change this for different dff calculation


dat$df.f=dat$dff_new_mip ###just change this for different dff calculation
out1=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.1)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.6"), minconc=0.1)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.1)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)


###############
ggplot(newdata1, aes(x=conc_um, y=p, color="V2")) + 
  geom_line(size=1)+
  #geom_ribbon(data=newdata1, aes(x=conc_um, ymin=pmin, ymax=pmax,), alpha=0.1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.6"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7 184V"), size=1)+
  #geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.6 184V"))+
  #geom_line(data=newdata4, aes(x=conc_um, y=p,  color="V2.7"))+
  #geom_ribbon(data=newdata2, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_ribbon(data=newdata4, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  geom_point(filter(dat, Sample=="V2.6"), mapping=aes(x=conc_um, y=df.f, color="V2.6"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=1)+
  #geom_point(data=dat_sum, mapping=aes(x=conc_um, y=Average, color=Sample),size=1)+ #this plots the average point
  #geom_point(filter(dat, Sample=="V2.6 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.6 184V"), size=0.5)+
  #geom_point(filter(dat, Sample=="V2.7"), mapping=aes(x=conc_um, y=df.f, color="V2.7"), size=0.5)+
  scale_x_log10()+
  #scale_y_continuous(limits = c(0, 55),
  #                   breaks = seq(0,55,10))  +
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  scale_color_manual(values = c("V2" = "#C8307E", "V2.6" = "#6cbd59", "V2.7 184V"="#4b81c3")) + 
  scale_fill_manual(values = c("V2" = "#C8307E", "V2.6" = "#6cbd59", "V2.7 184V"="#4b81c3"))+
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())

ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/FIGURE2/suppfig/250816_mip_JF635titration.pdf", width = 5.5, height = 4, dpi=300)


########
dat=read.csv('250108_neurontitrationcomb.csv')
dat=dplyr::filter(dat, Dye=="JF585")


dat$df.f=dat$dff_new_mip ###just change this for different dff calculation

#dat=dplyr::filter(dat, (conc_um==16.1 | conc_um==3.22)==FALSE)
out1=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.1)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.6"), minconc=0.1)

newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.1)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)

dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(df.f), stdev= sd(df.f))

ggplot(newdata1, aes(x=conc_um, y=p, color="V2")) + 
  geom_line(size=1)+
  #geom_ribbon(data=newdata1, aes(x=conc_um, ymin=pmin, ymax=pmax,), alpha=0.1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.6"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7 184V"), size=1)+
  #geom_ribbon(data=newdata2, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  #geom_ribbon(data=newdata4, aes(x=conc_um, ymin=pmin, ymax=pmax), alpha=0.1)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"),size=1)+
  geom_point(filter(dat, Sample=="V2.6"), mapping=aes(x=conc_um, y=df.f, color="V2.6"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=1)+
  scale_x_log10()+
  #scale_y_continuous(limits = c(0, 55),
  #                   breaks = seq(0,55,10))  +
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  scale_color_manual(values = c("V2" = "#C8307E", "V2.6" = "#6cbd59", "V2.7 184V"="#4b81c3")) + 
  scale_fill_manual(values = c("V2" = "#C8307E", "V2.6" = "#6cbd59", "V2.7 184V"="#4b81c3"))+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
ggsave("~/Documents/GS_Halo/MANUSCRIPT_PREP/FIGURE2/suppfig/250816_mip_JF585titration.pdf", width = 5.37, height = 4, dpi=300)


###############
