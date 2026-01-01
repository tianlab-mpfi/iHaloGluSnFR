library(ggplot2)
library(dplyr)
library(tidyr)
library(svglite)
library(drc)
library(broom)


titrationfxnfixedhills<-function(dat, minconc=0.24414063) {
  mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.4(fixed = c(-1, 0, NA, NA)) )
  #mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.5(fixed = c(-1, 0, NA, NA, 1)) )
  #mycurve <- drm(dat$df.f ~ dat$conc_um, fct = LL.4() )
  summary(mycurve)
  maxconc <- max(dat$conc_um, na.rm=TRUE)
  newdata<- expand.grid(conc_um=exp(seq(log(minconc/2), log(maxconc*2), length=maxconc*2)))
  #newdata<- expand.grid(conc_um=exp(seq(log(minconc/2), log(maxconc*2), length=1000)))
  #newdata=numeric(newdata)
  pm <- predict(mycurve, newdata, interval = "confidence")
  newdata$p <- pm[,1]
  newdata$pmin <- pm[,2]
  newdata$pmax <- pm[,3]
  return(list(newdata, mycurve))
}


dat=read.csv('251220_stabletitration.csv')
dat=dplyr::filter(dat, Dye=="JF635")


dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(dff_new_mip), stdev= sd(dff_new_mip)) 


dat$df.f=dat$dff_new_mip 

out1=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.0256)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.6"), minconc=0.0256)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.128)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)


###############
ggplot(newdata1, aes(x=conc_um, y=p, color="V2")) + 
  geom_line(size=1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.6"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7 184V"), size=1)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"), size=1)+
  geom_point(filter(dat, Sample=="V2.6"), mapping=aes(x=conc_um, y=df.f, color="V2.6"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=1)+
  scale_x_log10()+
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())

ggsave("250101_mip_dblexc_JF635titration.pdf", width = 5.37, height = 4, dpi=300)

###################
dat=read.csv('251220_stabletitration.csv')

dat=dplyr::filter(dat, Dye=="JF646")
dattry=dplyr::filter(dat, (Sample=="V2" & conc_um==3.22))


dat$df.f=dat$dff_new_mip 

out1=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.0256)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.6"), minconc=0.0256)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.128)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)

dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(df.f), stdev= sd(df.f))

ggplot(newdata1, aes(x=conc_um, y=p, color="V2")) + 
  geom_line(size=1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.6"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7 184V"), size=1)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"),size=1)+
  geom_point(filter(dat, Sample=="V2.6"), mapping=aes(x=conc_um, y=df.f, color="V2.6"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=1)+
  scale_x_log10()+
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())

ggsave("250101_mip_JF646titration.pdf", width = 5.37, height = 4, dpi=300)


########
dat=read.csv('251220_stabletitration.csv')
dat=dplyr::filter(dat, Dye=="JF585")

dat$df.f=dat$dff_new_mip 

out1=titrationfxnfixedhills(filter(dat, Sample=="V2"), minconc=0.0256)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Sample=="V2.6"), minconc=0.0256)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Sample=="V2.7 184V"), minconc=0.0256)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)

dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(df.f), stdev= sd(df.f))

ggplot(newdata1, aes(x=conc_um, y=p, color="V2")) + 
  geom_line(size=1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="V2.6"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="V2.7 184V"), size=1)+
  geom_point(filter(dat, Sample=="V2"), mapping=aes(x=conc_um, y=df.f, color="V2"),size=1)+
  geom_point(filter(dat, Sample=="V2.6"), mapping=aes(x=conc_um, y=df.f, color="V2.6"), size=1)+
  geom_point(filter(dat, Sample=="V2.7 184V"), mapping=aes(x=conc_um, y=df.f, color="V2.7 184V"), size=1)+
  scale_x_log10()+
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
ggsave("250101_mip_JF585titration.pdf", width = 5.37, height = 4, dpi=300)


###############

#dye comparison
dat=read.csv('240901_stabletitration.csv')
dat=dplyr::filter(dat, Sample=="V2.6")


dat$df.f=dat$dff_new_mip ###just change this for different dff calculation


out1=titrationfxnfixedhills(filter(dat, Dye=="JF635"), minconc=0.0256)
newdata1=out1[[1]] 
mycurve1=out1[[2]]
summary(mycurve1)

out2=titrationfxnfixedhills(filter(dat, Dye=="JF585"), minconc=0.0256)
newdata2=out2[[1]] 
mycurve2=out2[[2]]
summary(mycurve2)

out3=titrationfxnfixedhills(filter(dat, Dye=="JF646"), minconc=0.0256)
newdata3=out3[[1]] 
mycurve3=out3[[2]]
summary(mycurve3)


dat_sum<- group_by(dat, conc_um, Sample)%>%
  summarize(Average=mean(df.f), stdev= sd(df.f))


ggplot(newdata1, aes(x=conc_um, y=p, color="JF635") ) + 
  geom_line(size=1)+
  geom_line(data=newdata2, aes(x=conc_um, y=p,  color="JF585"), size=1)+
  geom_line(data=newdata3, aes(x=conc_um, y=p,  color="JF646"), size=1)+
  geom_point(filter(dat, Dye=="JF635"), mapping=aes(x=conc_um, y=df.f, color="JF635"),size=1)+
  geom_point(filter(dat, Dye=="JF585"), mapping=aes(x=conc_um, y=df.f, color="JF585"), size=1)+
  geom_point(filter(dat, Dye=="JF646"), mapping=aes(x=conc_um, y=df.f, color="JF646"), size=1)+
  scale_x_log10()+
  xlab("Glutamate (uM)") + ylab(expression(Delta~F/F[0])) + 
  theme_classic()+
  theme(axis.text.x=element_text(size=15), axis.text.y=element_text(size=15),
        axis.title.x=element_text(size=18), axis.title.y=element_text(size=15),
        title=element_text(size=15), legend.text=element_text(size=15), legend.title=element_blank())
ggsave("250101_mip_V26dyecomparison.pdf", width = 5.37, height = 4, dpi=300)
