
find.angle<-function(x1,y1,x2,y2)
{
	res<-atan((y1-y2)/(x1-x2))
	return(res)
}

all.nnorient<-function(ppp1)
{
	res<-c(1:ppp1$n)
	nn.pts<-nnwhich(ppp1)
	for(i in 1:ppp1$n)
	{
		res[i]<-90+find.angle(coords(ppp1)[i,1],coords(ppp1)[i,2],coords(ppp1)[nn.pts[i],1],coords(ppp1)[nn.pts[i],2])*180/pi
	
	}	
	return(res)
}

cal.lifespan.nems<-function(temp1,len1,wid1,depth1)
{

	kbotz<-8.62*10^(-5)
	mort<- -0.26*(log(depth1*pi*len1/2*wid1/2))+0.91
	beta<- 0.65/kbotz*(1/(temp1+273.15)-1/293.15) #check this
	res<-1/exp(mort-beta)
	return(res)
}

