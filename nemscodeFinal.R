source("nemsFunctions.R")
library(spatstat)
library(fitdistrplus)
library(mclust)
library(methods)
library(plyr)
library(selectspm)
library(spatstat)
library(spatstat.utils)
library(VGAM)
library(XML)
library(ggplot2)

library(mclust)
library(spatstat)
library(selectspm)

#Read in data and make ppp files.

f1<-0.01 #cm to m

par(mfrow=c(1,1))

anton.data<-read.delim("AntonData.txt")
plot(anton.data[,1:2])
marks.anton<-f1*(anton.data$Dmax+anton.data$Dmin)/2
win.anton<-clickpoly(add=TRUE)
ppp.anton<-ppp(anton.data[,1],anton.data[,2],window=win.anton,marks=marks.anton)



areaa.edge<-read.csv("areaA_edge.csv")
areaa.data<-read.csv("areaA_dex.csv")
win.areaa<-owin(poly=list(x=rev(areaa.edge[,1]*f1),y=rev(areaa.edge[,2]*f1)))
ppp.areaa<-ppp(areaa.data[,5]*f1,areaa.data[,6]*f1,window=win.areaa)

areab.edge<-read.csv("areaB_edge.csv")
areab.data<-read.csv("areaB_dex.csv")
win.areab<-owin(poly=list(x=rev(areab.edge[,1]*f1),y=rev(areab.edge[,2]*f1)))
ppp.areab<-ppp(areab.data[,5]*f1,areab.data[,6]*f1,window=win.areab)

data.cos<-read.csv("Cosauti_dex.csv")
data.ego<-read.csv("Egoreni_dex.csv")
plot(data.cos[,5:6])
win.cos<-clickpoly(add=TRUE)
plot(data.ego[,5:6])
win.ego<-clickpoly(add=TRUE)

ppp.ego<-ppp(data.ego[,5],data.ego[,6],window=win.ego,marks=data.ego[,7])
ppp.cos<-ppp(data.cos[,5],data.cos[,6],window=win.cos,marks=data.cos[,7])

leonov2006.edge<-read.csv("Leonov2006_edge.csv")
leonov2006.data<-read.csv("Leonov2006_dex.csv")
marks.leo<-f1*(leonov2006.data$DiscCx+leonov2006.data$DiscCx)/2
win.leonov2006<-owin(poly=list(x=rev(leonov2006.edge[,1]*f1),y=rev(leonov2006.edge[,2]*f1)))
ppp.leonov2006<-ppp(leonov2006.data[,3]*f1,leonov2006.data[,4]*f1,window=win.leonov2006,marks=marks.leo)


#plots of maps
par(mfrow=c(3,2))
plot(ppp.areaa,col="grey",main="Area A",cex=0.5,legend=FALSE)
plot(ppp.areaa,add=TRUE,cex=0.5,bg=nems.cols[1],pch=16,legend=FALSE)
plot(yardstick(0,0,1,0, txt = "1 meter"), add = TRUE)

plot(ppp.areab,col="grey",main="Area B",cex=0.5,legend=FALSE)
plot(ppp.areab,add=TRUE,cex=0.5,bg=nems.cols[2],pch=16,legend=FALSE)
plot(yardstick(3,-0.2,4,-0.2, txt = "1 meter"), add = TRUE)

plot(ppp.cos,col="grey",main="Cosauti",maxsize=0.032,legend=FALSE)
plot(ppp.cos,add=TRUE,bg=nems.cols[3],maxsize=0.032,legend=FALSE)
plot(yardstick(0,0.05,0.1,0.05, txt = "10 centimeters"), add = TRUE)

plot(ppp.ego,col="grey",main="Egoreni",maxsize=0.028,legend=FALSE)
plot(ppp.ego,add=TRUE,maxsize=0.028,bg=nems.cols[4],legend=FALSE)
plot(yardstick(0,0.1,0.1,0.1, txt = "10 centimeters"), add = TRUE)

plot(ppp.leonov2006,col="grey",main="Leonov 2006",maxsize=0.051,legend=FALSE)
plot(ppp.leonov2006,add=TRUE,bg=nems.cols[5],maxsize=0.051,legend=FALSE)
plot(yardstick(0,0.3,0.1,0.3, txt = "10 centimeters"), add = TRUE)

plot(ppp.anton,col="grey",main="Kolesnikov 2022",maxsize=10*0.345,legend=FALSE)
plot(ppp.anton,add=TRUE,bg=nems.cols[6],maxsize=10*0.345,legend=FALSE)
plot(yardstick(-12,60,-22,60, txt = "10 centimeters"), add = TRUE)


#Directionality
#nn
nn.areaa<-nnwhich(ppp.areaa)
nn.or.areaa<-all.nnorient(ppp.areaa)
ppp.areaa.ang<-ppp.areaa
marks(ppp.areaa.ang)<-nn.or.areaa

nn.areab<-nnwhich(ppp.areab)
nn.or.areab<-all.nnorient(ppp.areab)
ppp.areab.ang<-ppp.areab
marks(ppp.areab.ang)<-nn.or.areab

nn.cos<-nnwhich(ppp.cos)
nn.or.cos<-all.nnorient(ppp.cos)
ppp.cos.ang<-ppp.cos
marks(ppp.cos.ang)<-nn.or.cos

nn.ego<-nnwhich(ppp.ego)
nn.or.ego<-all.nnorient(ppp.ego)
ppp.ego.ang<-ppp.ego
marks(ppp.ego.ang)<-nn.or.ego

nn.leonov2006<-nnwhich(ppp.leonov2006)
nn.or.leonov2006<-all.nnorient(ppp.leonov2006)
ppp.leonov2006.ang<-ppp.leonov2006
marks(ppp.leonov2006.ang)<-nn.or.leonov2006

nn.anton<-nnwhich(ppp.anton)
nn.or.anton<-all.nnorient(ppp.anton)
ppp.anton.ang<-ppp.anton
marks(ppp.anton.ang)<-nn.or.anton

po.areaa<-envelope(unmark(ppp.areaa),pairorient,nsim=999,nrank=50,funargs=c(r1=0.01,r2=0.2))
po.areab<-envelope(unmark(ppp.areab),pairorient,nsim=999,nrank=50,funargs=c(r1=0.01,r2=0.2))

po.cos<-envelope(unmark(ppp.cos),pairorient,nsim=990,nrank=50,funargs=c(r1=0.01,r2=0.05))
po.ego<-envelope(unmark(ppp.ego),pairorient,nsim=990,nrank=50,funargs=c(r1=0.01,r2=0.05))

po.leonov2006<-envelope(unmark(ppp.leonov2006),pairorient,nsim=990,nrank=50,funargs=c(r1=0.01,r2=0.2))
po.anton<-envelope(unmark(ppp.anton),pairorient,nsim=990,nrank=50,funargs=c(r1=1,r2=10))


po.areaa<-pairorient(ppp.areaa,r1=0.01,r2=0.2)
po.areab<-pairorient(ppp.areab,r1=0.01,r2=0.2)

po.cos<-pairorient(ppp.cos,r1=0.01,r2=0.05)
po.ego<-pairorient(ppp.ego,r1=0.01,r2=0.05)

po.leonov2006<-pairorient(ppp.leonov2006,r1=0.01,r2=0.2)
po.anton<-pairorient(ppp.anton,r1=1,r2=10)


nems.cols<-c(1:6)
nems.cols[1]<-rgb(0, 0, 1,alpha = 0.5)
nems.cols[2]<-rgb(0, 0.1, 0.9,alpha = 0.5)
nems.cols[3]<-rgb(0, 0.5, 0,alpha = 0.5)
nems.cols[4]<-rgb(0.5, 0, 0,alpha = 0.5)
nems.cols[5]<-rgb(0.5, 0, 0.5,alpha = 0.5)
nems.cols[6]<-rgb(1, 0, 0,alpha = 0.5)

par(mfrow=c(3,2))
plot(po.areaa,col=nems.cols[1],main="Pair Orientation of Area A",legend=FALSE,xaxs ="i")
plot(po.areab,col=nems.cols[2],main="Pair Orientation of Area B",legend=FALSE,xaxs ="i")
plot(po.cos,col=nems.cols[3],main="Pair Orientation of Cosauti",legend=FALSE,xaxs ="i")
plot(po.ego,col=nems.cols[4],main="Pair Orientation of Egoreni",legend=FALSE,xaxs ="i")
plot(po.leonov2006,col=nems.cols[5],main="Pair Orientation of Leonov 2006",legend=FALSE,xaxs ="i")
plot(po.anton,col=nems.cols[6],main="Pair Orientation of Kolesnikov 2022",legend=FALSE,xaxs ="i")


par(mfrow=c(3,2))
plot(pairorient(ppp.areaa,r1=0.01,r2=0.2)$bordm,col=nems.cols[1],main="Relative directionality of Area A",legend=FALSE)
plot(pairorient(ppp.areab,r1=0.01,r2=0.2)$bordm,col=nems.cols[2],main="Relative directionality of Area B",legend=FALSE)

plot(pairorient(ppp.cos,r1=0.01,r2=0.2)$bordm,col=nems.cols[3],main="Relative directionality of Cosauti",legend=FALSE)
plot(pairorient(ppp.ego,r1=0.01,r2=0.2)$bordm,col=nems.cols[4],main="Relative directionality of Egoreni",legend=FALSE)

plot(pairorient(ppp.leonov2006,r1=0.01,r2=0.2)$bordm,col=nems.cols[5],main="Relative directionality of Leonov 2006",legend=FALSE0)
plot(pairorient(ppp.anton,r1=0.01,r2=0.2)$bordm,col=nems.cols[6],main="Relative directionality of Kolesnikov 2022",legend=FALSE)

###########
#pcfs and best model fits
env.pcf.areaa<-envelope(ppp.areaa,pcf,nsim=999,nrank=49,col=3)
env.pcf.areab<-envelope(ppp.areab,pcf,nsim=999,nrank=49,col=3)
env.pcf.cos<-envelope(ppp.cos,pcf,nsim=999,nrank=49,col=3)
env.pcf.ego<-envelope(ppp.ego,pcf,nsim=999,nrank=49,col=3)
env.pcf.leonov2006<-envelope(ppp.leonov2006,pcf,nsim=999,nrank=49,col=3)
env.pcf.anton<-envelope(ppp.anton,pcf,nsim=999,nrank=49,col=3)


f.ang<- function(m1, m2) {sin(m1 - m2)}

env.markcorr.areaa<-envelope(ppp.areaa.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))
env.markcorr.areab<-envelope(ppp.areab.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))
env.markcorr.cos<-envelope(ppp.cos.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))
env.markcorr.ego<-envelope(ppp.ego.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))
env.markcorr.leonov2006<-envelope(ppp.leonov2006.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))
env.markcorr.anton<-envelope(ppp.anton.ang,markcorr,nsim=999,nrank=49,col=4,funargs=c(f.ang,normalise=FALSE))


####################
par(mfrow=c(3,2))

plot(env.pcf.areaa,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,20),xlim=c(0,0.5),main="Area A PCF", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[1])
abline(h=1)

plot(env.pcf.areab,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,6),xlim=c(0,0.3),main="Area B PCF", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[2])
abline(h=1)

plot(env.pcf.cos,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,3),xlim=c(0,0.1),main="Cosauti PCF", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[3])
abline(h=1)

plot(env.pcf.ego,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,2),xlim=c(0,0.06),main="Egoreni PCF", xlab=substitute(paste(bold("Distance (cm)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[4])
abline(h=1)

plot(env.pcf.leonov2006,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,3),xlim=c(0,1.2),main="Leonov 2006 PCF", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[5])
abline(h=1)

plot(env.pcf.anton,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,4),xlim=c(0,14),main="Kolesnikov  PCF", xlab=substitute(paste(bold("Distance (cm)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[6])
abline(h=1)

####
par(mfrow=c(3,2))

plot(env.markcorr.areaa,legend=FALSE,xaxs="i",yaxs="i",main="Valcine? A", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[1])
abline(h=1)

plot(env.markcorr.areab,legend=FALSE,xaxs="i",yaxs="i",main="Valcine? B", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[2])
abline(h=1)

plot(env.markcorr.cos,legend=FALSE,xaxs="i",yaxs="i",main="Cosau?i", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[3])
abline(h=1)

plot(env.markcorr.ego,legend=FALSE,xaxs="i",yaxs="i",main="Egoreni", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[4])
abline(h=1)

plot(env.markcorr.leonov2006,legend=FALSE,xaxs="i",yaxs="i",main="Central Urals", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[5])
abline(h=1)

plot(env.markcorr.anton,legend=FALSE,xaxs="i",yaxs="i",main="White Sea", xlab=substitute(paste(bold("Distance (cm)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[6])
abline(h=1)

########
par(mfrow=c(3,6))
plot(env.pcf.areaa,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,20),xlim=c(0,0.5),main="Area A", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[1])
abline(h=1)

plot(env.pcf.areab,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,6),xlim=c(0,0.3),main="Area B", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[2])
abline(h=1)

plot(env.pcf.cos,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,3),xlim=c(0,0.1),main="Cosauti", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[3])
abline(h=1)

plot(env.pcf.ego,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,2),xlim=c(0,0.06),main="Egoreni", xlab=substitute(paste(bold("Distance (cm)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[4])
abline(h=1)

plot(env.pcf.leonov2006,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,3),xlim=c(0,1.2),main="Leonov 2006", xlab=substitute(paste(bold("Distance (m)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[5])
abline(h=1)

plot(env.pcf.anton,legend=FALSE,xaxs="i",yaxs="i",ylim=c(0,4),xlim=c(0,14),main="Kolesnikov ", xlab=substitute(paste(bold("Distance (cm)"))),ylab="PCF",lwd = 2,bty="n",col=nems.cols[6])
abline(h=1)

plot(po.areaa,col=nems.cols[1],main="",legend=FALSE,xaxs ="i")
plot(po.areab,col=nems.cols[2],main="",legend=FALSE,xaxs ="i")
plot(po.cos,col=nems.cols[3],main="",legend=FALSE,xaxs ="i")
plot(po.ego,col=nems.cols[4],main="",legend=FALSE,xaxs ="i")
plot(po.leonov2006,col=nems.cols[5],main="",legend=FALSE,xaxs ="i")
plot(po.anton,col=nems.cols[6],main="",legend=FALSE,xaxs ="i")
plot(env.markcorr.areaa,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,0.5),main="", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[1])
abline(h=1)

plot(env.markcorr.areab,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,0.3),main="", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[2])
abline(h=1)

plot(env.markcorr.cos,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,0.1),main="", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[3])
abline(h=1)

plot(env.markcorr.ego,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,0.06),main="", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[4])
abline(h=1)

plot(env.markcorr.leonov2006,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,0.15),main="", xlab=substitute(paste(bold("Distance (m)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[5])
abline(h=1)

plot(env.markcorr.anton,legend=FALSE,xaxs="i",yaxs="i",xlim=c(0,14),main="", xlab=substitute(paste(bold("Distance (cm)"))),ylab="MCF",lwd = 2,bty="n",col=nems.cols[6])
abline(h=1)



###
res<-res.areaA
	scaleR<-res[,1]
	xlim1<-c(0,50)#max(res[,10]))
	ylim1<-c(0,30)
	plot(res[,1],res[,10],col="grey80",type="l",ylim=ylim1,xlim=xlim1,cex.lab=1.5,xlab="Distance (cm)", ylab="PCF", yaxs="i",xaxs="i", bty="n", lwd.axis=2  )
	polygon(c(rev(scaleR),(scaleR)),c(rev(res[,11]),(res[,12])),col="grey80",border=NA)
	lines(smooth.spline(res[,1],res[,10],spar=0.35),lwd=3,col=2)
	#lines(res[,c(1,12)],col="black",lwd=2,lty=2)
	abline(h=1,cex=2,lty=2)


res.areaB<-read.delim("areaBres.txt")
###
res<-res.areaB
	scaleR<-res[,1]
	xlim1<-c(0,50)#max(res[,10]))
	ylim1<-c(0,10)
	plot(res[,1],res[,10],col="grey80",type="l",ylim=ylim1,xlim=xlim1,cex.lab=1.5,xlab="Distance (cm)", ylab="PCF", yaxs="i",xaxs="i", bty="n", lwd.axis=2  )
	polygon(c(rev(scaleR),(scaleR)),c(rev(res[,11]),(res[,12])),col="grey80",border=NA)
	lines(smooth.spline(res[,1],res[,10],spar=0.35),lwd=3,col=2)
	#lines(res[,c(1,12)],col="black",lwd=2,lty=2)
	abline(h=1,cex=2,lty=2)



###not used:

im.ppp.areaa<-density(ppp.areaa,0.1)

	fit.ppp.areaa.csr<-ppm(ppp.areaa~1, statistic="pcf")
	fit.ppp.areaa.hp<-kppm(ppp.areaa~im.ppp.areaa,statistic="pcf") 
	fit.ppp.areaa.tc<-kppm(ppp.areaa~1, statistic="pcf",cluster="Thomas")
	fit.ppp.areaa.htc<-kppm(ppp.areaa~im.ppp.areaa, statistic="pcf",cluster="Thomas")

	env.pcf.fit.ppp.areaa.csr<-(envelope(fit.ppp.areaa.csr, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.areaa.hp<-(envelope(fit.ppp.areaa.hp, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.areaa.tc<-(envelope(fit.ppp.areaa.tc, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.areaa.htc<-(envelope(fit.ppp.areaa.htc, pcf,savefuns=TRUE,nsim=99,nrank=4))

	gof.csr<-LF.gof(env.pcf.fit.ppp.areaa.csr)
	gof.hp<-LF.gof(env.pcf.fit.ppp.areaa.hp)
	gof.tc<-LF.gof(env.pcf.fit.ppp.areaa.tc)
	gof.htc<-LF.gof(env.pcf.fit.ppp.areaa.htc)

	fit.ppp.areaa.tc<-kppm(ppp.areaa~1, statistic="pcf",cluster="Thomas",statargs=c(0.01189, 14.136^2))
	env.pcf.fit.ppp.areaa.tc<-(envelope(fit.ppp.areaa.tc, pcf,savefuns=TRUE,nsim=19,nrank=1))
	
fit.ppp.areab.tc<-kppm(ppp.areab~1, statistic="pcf",cluster="Thomas",c(kappa, sigma2))
	env.pcf.fit.ppp.areab.tc<-(envelope(fit.ppp.areab.tc, pcf,savefuns=TRUE,nsim=99,nrank=4))

#great above 0.1
fitL.ppp.areaa.tc<-kppm(ppp.areaa~1, statistic="pcf",cluster="Thomas",rmin=0.1,rmax=0.5)
#below 0.05
fitS.ppp.areaa.tc<-kppm(ppp.areaa~1, statistic="pcf",cluster="Thomas",rmin=0.001,rmax=0.05)

#great above 0.05
fit.ppp.areab.tc<-kppm(ppp.areab~1, statistic="pcf",cluster="Thomas",rmin=0.13,rmax=0.25)
	env.pcf.fit.ppp.areab.tc<-(envelope(fit.ppp.areab.tc, pcf,savefuns=TRUE,nsim=19,nrank=1))
plot(env.pcf.fit.ppp.areab.tc,legend=FALSE,ylim=c(0,5))

#great for small ones
fit.ppp.areab.tc<-kppm(ppp.areab~1, statistic="pcf",cluster="Thomas",rmin=0.013,rmax=0.02)	
env.pcf.fit.ppp.areab.tc<-(envelope(fit.ppp.areab.tc, pcf,savefuns=TRUE,nsim=19,nrank=1))
plot(env.pcf.fit.ppp.areab.tc,legend=FALSE,ylim=c(2,6))

ppp.ego<-unmark(ppp.ego)
im.ppp.ego<-density(ppp.ego,)
	fit.ppp.ego.csr<-ppm(ppp.ego~1, statistic="pcf")
	fit.ppp.ego.hp<-kppm(ppp.ego~im.ppp.ego,statistic="pcf") 
	fit.ppp.ego.tc<-kppm(ppp.ego~1, statistic="pcf",cluster="Thomas")
	fit.ppp.ego.htc<-kppm(ppp.ego~im.ppp.ego, statistic="pcf",cluster="Thomas")

	env.pcf.fit.ppp.ego.csr<-(envelope(fit.ppp.ego.csr, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.ego.hp<-(envelope(fit.ppp.ego.hp, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.ego.tc<-(envelope(fit.ppp.ego.tc, pcf,savefuns=TRUE,nsim=99,nrank=4))
	env.pcf.fit.ppp.ego.htc<-(envelope(fit.ppp.ego.htc, pcf,savefuns=TRUE,nsim=99,nrank=4))

	gof.csr<-LF.gof(env.pcf.fit.ppp.ego.csr,rmin=0.02,rmax=0.06)
	gof.hp<-LF.gof(env.pcf.fit.ppp.ego.hp,rmin=0.02,rmax=0.06)
	gof.tc<-LF.gof(env.pcf.fit.ppp.ego.tc,rmin=0.02,rmax=0.06)
	gof.htc<-LF.gof(env.pcf.fit.ppp.ego.htc,rmin=0.02,rmax=0.06)

ppp.cos<-unmark(ppp.cos)
im.ppp.cos<-density(ppp.cos,)

	fit.ppp.cos.csr<-ppm(ppp.cos~1, statistic="pcf",rmin=2)
	fit.ppp.cos.hp<-kppm(ppp.cos~im.ppp.cos,statistic="pcf",rmin=2) 
	fit.ppp.cos.tc<-kppm(ppp.cos~1, statistic="pcf",cluster="Thomas",rmin=2)
	fit.ppp.cos.htc<-kppm(ppp.cos~im.ppp.cos, statistic="pcf",cluster="Thomas",rmin=2)

	env.pcf.fit.ppp.cos.csr<-(envelope(fit.ppp.cos.csr, pcf,savefuns=TRUE,nsim=9999,nrank=499,funargs=c(stoyan=0.7),rmin=2))
	env.pcf.fit.ppp.cos.hp<-(envelope(fit.ppp.cos.hp, pcf,savefuns=TRUE,nsim=9999,nrank=499,funargs=c(stoyan=0.7),rmin=2))
	env.pcf.fit.ppp.cos.tc<-(envelope(fit.ppp.cos.tc, pcf,savefuns=TRUE,nsim=9999,nrank=499,funargs=c(stoyan=0.7),rmin=2))
	env.pcf.fit.ppp.cos.htc<-(envelope(fit.ppp.cos.htc, pcf,savefuns=TRUE,nsim=9999,nrank=499,funargs=c(stoyan=0.7),rmin=2))

	gof.cos.csr<-LF.gof(env.pcf.fit.ppp.cos.csr,rmin=2)
	gof.cos.hp<-LF.gof(env.pcf.fit.ppp.cos.hp,rmin=2)
	gof.cos.tc<-LF.gof(env.pcf.fit.ppp.cos.tc,rmin=2)
	gof.cos.htc<-LF.gof(env.pcf.fit.ppp.cos.htc,rmin=2)

###

ppp.leonov2006<-unmark(ppp.leonov2006)
im.ppp.leonov2006<-density(ppp.leonov2006,)
	fit.ppp.leonov2006.csr<-ppm(ppp.leonov2006~1, statistic="pcf")
	fit.ppp.leonov2006.hp<-kppm(ppp.leonov2006~im.ppp.leonov2006,statistic="pcf") 
	fit.ppp.leonov2006.tc<-kppm(ppp.leonov2006~1, statistic="pcf",cluster="Thomas")
	fit.ppp.leonov2006.htc<-kppm(ppp.leonov2006~im.ppp.leonov2006, statistic="pcf",cluster="Thomas")

	env.pcf.fit.ppp.leonov2006.csr<-(envelope(fit.ppp.leonov2006.csr, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.leonov2006.hp<-(envelope(fit.ppp.leonov2006.hp, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.leonov2006.tc<-(envelope(fit.ppp.leonov2006.tc, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.leonov2006.htc<-(envelope(fit.ppp.leonov2006.htc, pcf,savefuns=TRUE,nsim=999,nrank=49))

	gof.csr.leonov2006<-LF.gof(env.pcf.fit.ppp.leonov2006.csr)
	gof.hp.leonov2006<-LF.gof(env.pcf.fit.ppp.leonov2006.hp)
	gof.tc.leonov2006<-LF.gof(env.pcf.fit.ppp.leonov2006.tc)
	gof.htc.leonov2006<-LF.gof(env.pcf.fit.ppp.leonov2006.htc)

ppp.anton<-unmark(ppp.anton)
im.ppp.anton<-density(ppp.anton,)
	fit.ppp.anton.csr<-ppm(ppp.anton~1, statistic="pcf")
	fit.ppp.anton.hp<-kppm(ppp.anton~im.ppp.anton,statistic="pcf") 
	fit.ppp.anton.tc<-kppm(ppp.anton~1, statistic="pcf",cluster="Thomas")
	fit.ppp.anton.htc<-kppm(ppp.anton~im.ppp.anton, statistic="pcf",cluster="Thomas")

	env.pcf.fit.ppp.anton.csr<-(envelope(fit.ppp.anton.csr, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.anton.hp<-(envelope(fit.ppp.anton.hp, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.anton.tc<-(envelope(fit.ppp.anton.tc, pcf,savefuns=TRUE,nsim=999,nrank=49))
	env.pcf.fit.ppp.anton.htc<-(envelope(fit.ppp.anton.htc, pcf,savefuns=TRUE,nsim=999,nrank=49))

	gof.csr.anton<-LF.gof(env.pcf.fit.ppp.anton.csr)
	gof.hp.anton<-LF.gof(env.pcf.fit.ppp.anton.hp)
	gof.tc.anton<-LF.gof(env.pcf.fit.ppp.anton.tc)
	gof.htc.anton<-LF.gof(env.pcf.fit.ppp.anton.htc)

