# test -- load data:
library(sp)
data(meuse)
coordinates(meuse) = ~x+y
data(meuse.grid)
gridded(meuse.grid) = ~x+y

library(gstat)
# test -- idw
meuse.grid$idw <- idw0(zinc~1, meuse, meuse.grid)[,1]
x <- idw(zinc~1, meuse, meuse.grid)
all.equal(x$var1.pred, meuse.grid$idw)
spplot(meuse.grid["idw"],col.regions=bpy.colors())
v = vgm(1, "Exp", 500)
# test sk:
x0 <- krige0(zinc~1, meuse, meuse.grid, v, beta = 500, computeVar = TRUE)
rownames(x0$pred)=NULL
x <- krige(zinc~1, meuse, meuse.grid, v, beta = 500)
all.equal(x$var1.pred, x0$pred[,1])
all.equal(x$var1.var, x0$var)
# test ok:
x0 <- krige0(zinc~1, meuse, meuse.grid, v, computeVar = TRUE)
rownames(x0$pred)=NULL
names(x0$var)=NULL
x <- krige(zinc~1, meuse, meuse.grid, v)
all.equal(x$var1.pred, x0$pred[,1])
all.equal(x$var1.var, x0$var)
# test uk:
x0 <- krige0(zinc~sqrt(dist), meuse, meuse.grid, v, computeVar = TRUE)
rownames(x0$pred)=NULL
names(x0$var)=NULL
x <- krige(zinc~sqrt(dist), meuse, meuse.grid, v)
all.equal(x$var1.pred, x0$pred[,1])
all.equal(x$var1.var, x0$var)

# test full covariance: the variance of the mean of a few prediction errors
# is the block kriging variance for the block made of these points
offs = data.frame(x = c(0, 300, 0, 500), y = c(0, 0, 400, 600))
x0 = SpatialPoints(cbind(x = 179000, y = 331000))
pts = SpatialPoints(cbind(x = 179000 + offs$x, y = 331000 + offs$y))
ok = krige0(zinc~1, meuse, pts, v, computeVar = TRUE, fullCovariance = TRUE)
x <- krige(zinc~1, meuse, x0, v, block = offs)
stopifnot(all.equal(mean(ok$var), x$var1.var))
sk = krige0(zinc~1, meuse, pts, v, beta = 500, computeVar = TRUE, fullCovariance = TRUE)
x <- krige(zinc~1, meuse, x0, v, block = offs, beta = 500)
stopifnot(all.equal(mean(sk$var), x$var1.var))
# krigeST with a single time step should give the same:
library(spacetime)
t0 = as.POSIXct("2020-01-01", tz = "UTC")
st = STFDF(geometry(meuse), t0, meuse@data["zinc"], t0 + 3600)
st0 = STF(pts, t0, t0 + 3600)
m = vgmST("separable", space = v, time = vgm(1, "Exp", 1), sill = 1)
attr(m, "temporal unit") = "hours"
x <- krigeST(zinc~1, st, st0, m, computeVar = TRUE, fullCovariance = TRUE)
stopifnot(all.equal(c(x$var), c(ok$var)))
m = vgmST("metric", joint = v, stAni = 1)
attr(m, "temporal unit") = "hours"
x <- krigeST(zinc~1, st, st0, m, beta = 500, computeVar = TRUE, fullCovariance = TRUE)
stopifnot(all.equal(c(x$var), c(sk$var)))
