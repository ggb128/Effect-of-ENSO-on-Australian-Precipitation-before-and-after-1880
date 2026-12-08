# Effect-of-ENSO-on-Australian-Precipitation-before-and-after-1880
## Authors
Salome Gerber and Gian Baumann
## Context/Description
We did a composite analysis of australian precipitation before (1421-1880) and after 1880 (1880-2008) during ENSO years. The ENSO years we calculated the NINO3.4 Index from the 2 meter temperature data from ModE-RA and the precipitation composites were calculated from the precipiation data from ModE-RA. We focused on the anomalies during these years.
## When you did it
We did this analysis in the autumn semester 2026.
## what it contains
It contains the code for the calculation from the composites, the calculation of the ENSO Index and the code for our plots. We used AI for the plot code, because we had several issues with the colorscale.
## Contacts
gian.baumm@students.unibe.ch \newline
salome.gerber@students.unibe.ch
## manual (where to find what in the code)
The code has many notes which should help to find every part of the analysis:

library(ncdf4)
library(maps)
library(abind)
library(RColorBrewer)

f1 <- nc_open("C:/Users/Gian/OneDrive/Desktop/Climate Science Master/climatology III/ModE-RA_ensmean_totprec_abs_1420-2009.nc")
f2 <- nc_open("C:/Users/Gian/OneDrive/Desktop/Climate Science Master/climatology III/ModE-RA_ensmean_temp2_abs_1420-2009.nc")
#nino3.4 <- read.table("C:/Users/Gian/OneDrive/Desktop/Climate Science Master/climatology III/ENSO34.txt", header=T)
#nino3.4_before<-nino3.4[nino3.4[,1]>=1421 & nino3.4[,1]<=1880,]
#####Analysis before 1880######
yr_before <- c(1421:1880)
nyr <- length(yr_before)
#Calculate the Nino3.4 index from Mode-Ra
temp.jfmam <- array(NA, dim=c(length(lon),length(lat),nyr))

for (i in 1:nyr) {
  st <- (i-1)*12 + 1   # Januar des Jahres i
  temp.jfmam[,,i] <- rowMeans(ncvar_get(f2, varid="temp2",
                                      start=c(1,1,st), count=c(-1,-1,5)), dims=2, na.rm=TRUE)

}
sellon <- (lon<(-120))&(lon>(-170))
sellat <- (lat<5)&(lat>(-5))
nino3.4_before <- apply(temp.jfmam[sellon,sellat,],3,mean)


idx <- as.numeric(scale(nino3.4_before))
lanina_years <- yr_before[idx<(-1.5)]
elnino_years <- yr_before[idx>1.5]


#for the precipitation data f1
f1$dim
length(f1$dim)
f1$dim[[1]]
f1$dim[[1]]$name
f1$dim[[1]]$units
f1$dim[[2]]$units

time <- f1$dim[[1]]$vals ## note that unit is "months since 1421-01-15 00:00:00"
lon <- f1$dim[[2]]$vals
lat <- f1$dim[[3]]$vals



#ENSO max in australia
prec.son <- array(NA, dim=c(length(lon),length(lat),nyr))

#ENSO min in australia
prec.jja <- array(NA, dim=c(length(lon),length(lat),nyr))

for (i in 1:nyr) {
  st <- (i-1)*12 + 9   # september des Jahres i
  prec.son[,,i] <- rowMeans(ncvar_get(f1, varid="totprec",
                                       start=c(1,1,st), count=c(-1,-1,3)), dims=2, na.rm=TRUE)

}

for (i in 1:nyr) {
  st <- (i-1)*12 + 6   # Juni des Jahres i
  prec.jja[,,i] <- rowMeans(ncvar_get(f1, varid="totprec",
                                      start=c(1,1,st), count=c(-1,-1,3)), dims=2, na.rm=TRUE)
  
}

dim(prec.son)
dim(prec.jja)



#We need to match the ElNino and LaNIna events with the ModEra years:
lag <- 1
match_ElNino <- match(elnino_years-lag,yr_before)
match_LaNina <- match(lanina_years-lag,yr_before) 

#we want to calculate anomalies of winter and spring so called composites
comp.ElNino.prec.son <- apply(prec.son[,,match_ElNino],c(1,2),mean,na.rm=TRUE)
comp.ElNino.prec.jja <- apply(prec.jja[,,match_ElNino],c(1,2),mean,na.rm=TRUE)

comp.LaNina.prec.son <- apply(prec.son[,,match_LaNina],c(1,2),mean,na.rm=TRUE)
comp.LaNina.prec.jja <- apply(prec.jja[,,match_LaNina],c(1,2),mean,na.rm=TRUE)

# We express the composites relative to a reference period: Here: seasonal Mean of all year
ref.prec.son <- apply(prec.son,c(1,2),mean,na.rm=TRUE)
ref.prec.jja <- apply(prec.jja,c(1,2),mean,na.rm=TRUE)

# Now we get for the difference between composites and reference period
anom.ElNino.prec.son <- comp.ElNino.prec.son-ref.prec.son
anom.ElNino.prec.jja <- comp.ElNino.prec.jja-ref.prec.jja
anom.LaNina.prec.son <- comp.LaNina.prec.son-ref.prec.son
anom.LaNina.prec.jja <- comp.LaNina.prec.jja-ref.prec.jja

#For the difference of the composites between El Nino and La Nina
diff.prec.son <- comp.ElNino.prec.son-comp.LaNina.prec.son
diff.prec.jja <- comp.ElNino.prec.jja-comp.LaNina.prec.jja


Australia_x <- which(lon >=110 & lon <= 155)
Australia_y <- which(lat >=-45 & lat <= -10)
Australia_y_bound <- which(lat >=-45 & lat <= -15)
x <- lon[Australia_x ]
y <- rev(lat[Australia_y])

# For the plot of the ElNino anomalies in australian spring we get:
boundary <- anom.ElNino.prec.son[Australia_x,rev(Australia_y_bound)]
z_anom.ElNino.prec.son <- anom.ElNino.prec.son[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.ElNino.prec.son <- pmin(pmax(z_anom.ElNino.prec.son,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.ElNino.prec.son*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "El Niño SON Precipitation Anomaly (1421-1880)",
  cex.main=1)
par(op)
# For the plot of the LaNina anomalies in australian spring we get:
boundary <- anom.LaNina.prec.son[Australia_x,rev(Australia_y_bound)]
z_anom.LaNina.prec.son <- anom.LaNina.prec.son[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.LaNina.prec.son <- pmin(pmax(z_anom.LaNina.prec.son,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.LaNina.prec.son*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "La Niña SON Precipitation Anomaly (1421-1880)",
  cex.main=1)
par(op)

# For the plot of the ElNino anomalies in australian winter we get:
boundary <- anom.ElNino.prec.jja[Australia_x,rev(Australia_y_bound)]
z_anom.ElNino.prec.jja <- anom.ElNino.prec.jja[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.ElNino.prec.jja <- pmin(pmax(z_anom.ElNino.prec.jja,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.ElNino.prec.jja*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "El Niño JJA Precipitation Anomaly (1421-1880)",
  cex.main=1)
par(op)

# For the plot of the LaNina anomalies in australian winter we get:
boundary <- anom.LaNina.prec.jja[Australia_x,rev(Australia_y_bound)]
z_anom.LaNina.prec.jja <- anom.LaNina.prec.jja[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.LaNina.prec.jja <- pmin(pmax(z_anom.LaNina.prec.jja,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.LaNina.prec.jja*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "La Niña JJA Precipitation Anomaly (1421-1880)",
  cex.main=1)
par(op)


######Analysis after 1880
yr_after <- c(1880:2008)
nyr_after <- length(yr_after)
temp.jfmam_after <- array(NA, dim=c(length(lon),length(lat),nyr_after))

for (i in 1:nyr_after) {
  st <- (i-1)*12 + 1   # Januar des Jahres i
  temp.jfmam_after[,,i] <- rowMeans(ncvar_get(f2, varid="temp2",
                                        start=c(1,1,st), count=c(-1,-1,5)), dims=2, na.rm=TRUE)
  
}
sellon <- (lon<(-120))&(lon>(-170))
sellat <- (lat<5)&(lat>(-5))
nino3.4_after <- apply(temp.jfmam_after[sellon,sellat,],3,mean)


idx_after <- as.numeric(scale(nino3.4_after))
lanina_years_after <- yr_after[idx_after<(-1.5)]
elnino_years_after <- yr_after[idx_after>1.5]


nyr <- length(yr_after)

#ENSO max in australia
prec.son_after <- array(NA, dim=c(length(lon),length(lat),nyr_after))

#ENSO min in australia
prec.jja_after <- array(NA, dim=c(length(lon),length(lat),nyr_after))

for (i in 1:nyr) {
  st <- (i-1)*12 + 9   # september des Jahres i
  prec.son_after[,,i] <- rowMeans(ncvar_get(f1, varid="totprec",
                                      start=c(1,1,st), count=c(-1,-1,3)), dims=2, na.rm=TRUE)
  
}

for (i in 1:nyr) {
  st <- (i-1)*12 + 6   # Juni des Jahres i
  prec.jja_after[,,i] <- rowMeans(ncvar_get(f1, varid="totprec",
                                      start=c(1,1,st), count=c(-1,-1,3)), dims=2, na.rm=TRUE)
  
}




#We need to match the ElNino and LaNIna events with the ModEra years:
lag <- 1
match_ElNino <- match(elnino_years_after-1,yr_after)
match_LaNina <- match(lanina_years_after-1,yr_after) 

#we want to calculate anomalies of winter and spring so called composites
comp.ElNino.prec.son_after <- apply(prec.son_after[,,match_ElNino],c(1,2),mean,na.rm=TRUE)
comp.ElNino.prec.jja_after <- apply(prec.jja_after[,,match_ElNino],c(1,2),mean,na.rm=TRUE)

comp.LaNina.prec.son_after <- apply(prec.son_after[,,match_LaNina],c(1,2),mean,na.rm=TRUE)
comp.LaNina.prec.jja_after <- apply(prec.jja_after[,,match_LaNina],c(1,2),mean,na.rm=TRUE)

# We express the composites relative to a reference period: Here: seasonal Mean of all year
ref.prec.son_after <- apply(prec.son_after,c(1,2),mean,na.rm=TRUE)
ref.prec.jja_after <- apply(prec.jja_after,c(1,2),mean,na.rm=TRUE)

# Now we get for the difference between composites and reference period
anom.ElNino.prec.son_after <- comp.ElNino.prec.son_after-ref.prec.son_after
anom.ElNino.prec.jja_after <- comp.ElNino.prec.jja_after-ref.prec.jja_after
anom.LaNina.prec.son_after <- comp.LaNina.prec.son_after-ref.prec.son_after
anom.LaNina.prec.jja_after <- comp.LaNina.prec.jja_after-ref.prec.jja_after

#For the difference of the composites between El Nino and La Nina
diff.prec.son_after <- comp.ElNino.prec.son_after-comp.LaNina.prec.son_after
diff.prec.jja_after <- comp.ElNino.prec.jja_after-comp.LaNina.prec.jja_after


Australia_x <- which(lon >=110 & lon <= 155)
Australia_y <- which(lat >=-45 & lat <= -10)
Australia_y_bound <- which(lat >=-45 & lat <= -15)
x <- lon[Australia_x ]
y <- rev(lat[Australia_y])

# For the plot of the ElNino anomalies in australian spring we get:
boundary <- anom.ElNino.prec.son_after[Australia_x,rev(Australia_y_bound)]
z_anom.ElNino.prec.son_after <- anom.ElNino.prec.son_after[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.ElNino.prec.son_after <- pmin(pmax(z_anom.ElNino.prec.son_after,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.ElNino.prec.son_after*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "El Niño SON Precipitation Anomaly (1880-2008)",
  cex.main=1)
par(op)

# For the plot of the LaNina anomalies in australian spring we get:
boundary <- anom.LaNina.prec.son_after[Australia_x,rev(Australia_y_bound)]
z_anom.LaNina.prec.son_after <- anom.LaNina.prec.son_after[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.LaNina.prec.son_after <- pmin(pmax(z_anom.LaNina.prec.son_after,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.LaNina.prec.son_after*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "La Niña SON Precipitation Anomaly (1880-2008)",
  cex.main=1)
par(op)


# For the plot of the ElNino anomalies in australian winter we get:
boundary <- anom.ElNino.prec.jja_after[Australia_x,rev(Australia_y_bound)]
z_anom.ElNino.prec.jja_after <- anom.ElNino.prec.jja_after[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.ElNino.prec.jja_after <- pmin(pmax(z_anom.ElNino.prec.jja_after,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.ElNino.prec.jja_after*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "El Niño JJA Precipitation Anomaly (1880-2008)",
  cex.main=1)
par(op)

# For the plot of the LaNina anomalies in australian winter we get:
boundary <- anom.LaNina.prec.jja_after[Australia_x,rev(Australia_y_bound)]
z_anom.LaNina.prec.jja_after <- anom.LaNina.prec.jja_after[Australia_x,rev(Australia_y)]
lim <- max(abs(boundary), na.rm=TRUE)
mylevs <-lim*(c(0:10)-5)/5
z_anom.LaNina.prec.jja_after <- pmin(pmax(z_anom.LaNina.prec.jja_after,-lim*0.99),lim*0.99)
mycol <- brewer.pal(10,"BrBG")

op <- par(mar = c(5, 7, 4, 3)) 
filled.contour(
  x,
  y,
  z_anom.LaNina.prec.jja_after*86400*30,
  levels = mylevs*86400*30,
  col = mycol,
  key.title = title(main = "mm/month", cex.main = 0.8, line = 0.5),
  plot.axes = {
    axis(1)
    axis(2)
    map("world", interior = FALSE, add = TRUE)
  },
  xlab = "Longitude",
  ylab = "Latitude",
  main = "La Niña JJA Precipitation Anomaly (1880-2008)",
  cex.main=1)
par(op)
## generate QR-CODe with the link to the overview (which links directly to the folder an readme file) 
