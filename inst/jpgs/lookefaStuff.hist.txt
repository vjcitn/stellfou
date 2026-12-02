library(SpatialData.data)
ls(2)
xen = JanesickBreastXeniumRep1()
xen
library(SpatialData.plot)
ls(2)
plotImage() + image(xen)
?plotImage
plotSpatialData() + plotImage(xen)
plotSpatialData() + plotImage(xen,1)
plotSpatialData() + plotImage(xen,2)
xen
plotSpatialData() + plotShapes(xen)
plotSpatialData() + plotShape(xen)
search()
ls(2)
?bbox
ls(3)
?crop
a <- sf::st_bbox(c(xmin=5000, xmax=15000, ymin=10000, ymax=20000))
cc = crop(xen, a)
cc
getwd()
savehistory(file="workxen.hist.txt")
plotSpatialData() + plotShape(cc)
str(cc)
saveRDS(cc, file="croppedXen.rds")
getwd()
search()
library(stellfou)
ls(2)
?compute_efa
?extract_cell_boundaries
cc
croppedSFE = as(cc, "SpatialFeatureExperiment")
library(SpatialFeatureExperiment)
croppedSFE = as(cc, "SpatialFeatureExperiment")
extract_cell_boundaries
cc
shapes(cc,1)
shape(cc,1)
shape(cc,1)@data
plot(shape(cc,1)@data)
savehistory(file="findBoundaries.cropped.hist.txt")
plot(shape(cc,1)@data)$cell_id |> head()
shape(cc,1)@data$cell_id |> head()
shape(cc,1)@data |> select(cell_id)
shape(cc,1)@data |> select(cell_id) |> ddbs_collect() |> head()
shape(cc,1)@data |> select(cell_id) |> st_as_sf() |> head()
library(sf)
shape(cc,1)@data |> select(cell_id) |> st_as_sf() |> head()
shape(cc,1)@data |> select(cell_id) |> st_as_sf() |> select(cell_id) |> head()
ls()
xen
cc
search()
library(SFEData)
ls(2)
jan = XeniumOutput("v2")
jan = XeniumOutput("v2")
jan
janx = readXenium(jan)
janx
library(stellfou)
search()
ls(2)
search()
ls(5)
?compute_efa
bou = extract_cell_boundaries(janx)
class(bou)
names(bou)
?compute_efa
efa1 = compute_efa(bou)
class(efa1)
length(efa1)
names(efa1)
table(efa1$valid)
?compute_efa
vignette(package="stellfou")
ls(5)
?plot_efa_reconstruction
names(bou)
bou[1:50]
bou[1:5]
str(bou)
str(bou[[1]])
names(bou[[1]]) |> head()
length(bou)
str(bou[[1]])
plot(bou[[1]])
str(bou[[1]])
str(bou)
names(bou[[1]])
names(bou)
names(bou) |> head()
c5 = .Last.value
plot_efa_reconstruction(boundaries=bou, cell_ids=c5, efa_result=efa1)
ls(5)
bou[[1]]
bou[[1]] |> str()
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000)
dev.off()
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000)
)
dev.off()
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000))
plot(bou[[1]], new=FALS)
plot(bou[[1]], new=FALSE)
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000))
plot(bou[[1]], new=TRUE)
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000))
points(bou[[1]])
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000))
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000), pch=".", cex=.1)
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000), pch=".", cex=.5)
plot(0,0,ylim=c(-1000,1000), xlim=c(0,1000), pch=".", cex=.1)
points(bou[[1]], cex=.5, pch=".")
plot(0,0,ylim=c(-1000,1000), xlim=c(200,600), pch=".", cex=.1)
points(bou[[1]], cex=.5, pch=".")
plot(0,0,ylim=c(-1000,-500), xlim=c(200,600), pch=".", cex=.1)
points(bou[[1]], cex=.5, pch=".")
for (i in 1:20) points(bou[[i]], cex=.5, pch=".")
for (i in 1:200) points(bou[[i]], cex=.5, pch=".")
for (i in 1:2000) points(bou[[i]], cex=.5, pch=".")
for (i in 1:5000) points(bou[[i]], cex=.5, pch=".")
length(bou)
bou[[1]]
library(sf)
search()
ls(3)
str(bou[[1]])
st_polygon(bou[[1]])
?st_polygon
st_polygon(bou)
st_multiline(bou)
?st_polygon
st_multilinestring(bou)
st_multilinestring(bou[1:5])
st_multilinestring(bou[1:5]) -> kk
plot(kk)
st_multilinestring(bou[1:50]) -> kk
plot(kk)
st_multilinestring(bou[1:500]) -> kk
plot(kk)
st_multilinestring(bou[1:1500]) -> kk
plot(kk)
st_multilinestring(bou[1:2500]) -> kk
plot(kk)
st_multilinestring(bou[1:5000]) -> kk
plot(kk)
savehistory(file="exploreBouMod.hist.txt")
plot_efa_reconstruction(boundaries=bou, cell_ids=c5, efa_result=efa1)
efa1[[1]]
head(efa1)
str(efa1)
savehistory(file="lookefaStuff.hist.txt")
