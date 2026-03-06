#article figures
library(magick)
###0.01
r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.01.png")
r <- 
  magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.01.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.01.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.01.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.01.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

a <- image_append(c(i,u,y,t), stack = F)
## 0.2
r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.2.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.2.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.2.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.2.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.2.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

s <- image_append(c(i,u,y,t), stack = F)

## 0.01_0.3
r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.3.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.3.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.3.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.3.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.3.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

d <- image_append(c(i,u,y,t), stack = F)

## 0.01_0.5
r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.5.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.5.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.5.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.5.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.5.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

f <- image_append(c(i,u,y,t), stack = F)

## 0.01_0.7
r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.7.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.7.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.7.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.7.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.7.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

g <- image_append(c(i,u,y,t), stack = F)

### 0.01_0.8

r <- magick::image_read("plots/2corr2points_m1point1/0.01_0.8.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_0.8.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_0.8.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_0.8.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_0.8.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

h <- image_append(c(i,u,y,t), stack = F)

##1
r <- magick::image_read("plots/2corr2points_m1point1/0.01_1.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m1point2/0.01_1.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m1point3/0.01_1.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m1point4/0.01_1.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

i <- magick::image_read("plots/2corr2points_m1point5/0.01_1.png")
i <- magick::image_crop(i, geometry = "320x310+80+70")

j <- image_append(c(i,u,y,t), stack = F)

aa <- image_append(c(j,h,g,f,d,s,a), stack = TRUE)

image_write(aa, path = "plots/2corr2points.m1_0.01.png", format = "png")

#for mesh 2
###0.01
r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.01.png")
r <- 
  magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.01.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.01.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.01.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

a <- image_append(c(u,t), stack = F)
## 0.2
r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.2.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.2.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.2.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.2.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

s <- image_append(c(u,t), stack = F)

## 0.01_0.3
r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.3.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.3.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.3.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.3.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

d <- image_append(c(u,t), stack = F)

## 0.01_0.5
r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.5.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.5.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.5.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.5.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

f <- image_append(c(u,t), stack = F)

## 0.01_0.7
r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.7.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.7.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.7.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.7.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

g <- image_append(c(u,t), stack = F)

### 0.01_0.8

r <- magick::image_read("plots/2corr2points_m2point1/0.01_0.8.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_0.8.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_0.8.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_0.8.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

h <- image_append(c(u,t), stack = F)

##1
r <- magick::image_read("plots/2corr2points_m2point1/0.01_1.png")
r <- magick::image_crop(r, geometry = "320x310+80+70")

t <- magick::image_read("plots/2corr2points_m2point2/0.01_1.png")
t <- magick::image_crop(t, geometry = "320x310+80+70")

y <- magick::image_read("plots/2corr2points_m2point3/0.01_1.png")
y <- magick::image_crop(y, geometry = "320x310+80+70")

u <- magick::image_read("plots/2corr2points_m2point4/0.01_1.png")
u <- magick::image_crop(u, geometry = "320x310+80+70")

j <- image_append(c(u,t), stack = F)

ss <- image_append(c(j,h,g,f,d,s,a), stack = TRUE)

image_write(ss, path = "plots/2corr2points.m2_0.01.png", format = "png")

ss <- magick::image_read("plots/2corr2points.m2_0.01.png")

aa <- magick::image_read("plots/2corr2points.m1_0.01.png")

ssf <- ss |>
  image_border(color = "white", geometry = "35x35") |>  # frame thickness
  image_border(color = "black", geometry = "3x3") |>
  image_border(color = "white", geometry = "40x10")

aaf <- aa |>
  image_border(color = "white", geometry = "35x35") |>  # frame thickness
  image_border(color = "black", geometry = "3x3") |>
  image_border(color = "white", geometry = "40x10")

pp <- image_append(c(aaf,ssf), stack = F)

l <- magick::image_read("plots/legend_onlym1.png")
ll <- l |>
  image_scale("70%") |>
  image_scale("x700%") |>
  image_crop(geometry = "200x3360+00+1200") |>
  image_border(color = "white", geometry = "90x300") |>
  image_annotate(
    text = "1.0",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "+0-1320"
  ) |>
  image_annotate(
    text = "0.8",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-880"
  ) |>
  image_annotate(
    text = "0.6",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-440"
  ) |>
  image_annotate(
    text = "0.4",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-00"
  ) |>
  image_annotate(
    text = "0.2",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0+440"
  ) |>
  image_crop("330x3120+120+80")

img <- 
  image_append(c(pp,ll), stack = F)

image_write(img, path = "plots/2corr2points_0.01.new.png", format = "png")

b <- pp |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+7
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-921
"
  ) |> #################################
image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+1570+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-921
"
  ) |> #################################
image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+1895+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1895-921
"
  ) |> #################################
image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+440+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+440-921
"
  ) |> #################################
image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+760+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+760-921
"
  ) |> #################################



image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+1080+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1080-921
"
  ) #|> #################################

####
####
####

bb <- b |>
  image_annotate(
    text = "0.5",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+7
"
  ) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+325+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+365-921
"
  ) 
####
####
####

bb <- bb |> 
  image_annotate(
    text = "0.5",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+7
"
  ) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1763+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1803-921
"
  ) 

####
####
bb <- bb |> 
  image_annotate(
    text = "0.5",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2143+7
"
  ) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2143+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2143+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2126+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2143-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2143-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+2156-921
"
  ) 


####
####
####

bb <- bb |> image_annotate(
  text = "0.5",
  size = 30,
  color = "red",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+662+7
"
) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+662+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+662+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+650+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+662-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+662-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+685-921
"
  ) 
####
####

bb <- bb |> image_annotate(
  text = "0.5",
  size = 30,
  color = "red",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+983+7
"
) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+983+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+983+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+968+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+983-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+983-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1003-921
"
  )#|> #################################



bb <- bb |> image_annotate(
  text = "0.5",
  size = 30,
  color = "red",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+1346+7
"
) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1346+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1346+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1331+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1346-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1346-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1362-921
"
  ) #|> #################################

l <- magick::image_read("plots/legend_onlym1.png")
ll <- l |>
  image_scale("70%") |>
  image_scale("x700%") |>
  image_crop(geometry = "200x3360+00+1200") |>
  image_border(color = "white", geometry = "90x300") |>
  image_annotate(
    text = "1.0",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "+0-1320"
  ) |>
  image_annotate(
    text = "0.8",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-880"
  ) |>
  image_annotate(
    text = "0.6",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-440"
  ) |>
  image_annotate(
    text = "0.4",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-00"
  ) |>
  image_annotate(
    text = "0.2",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0+440"
  ) |>
  image_crop("330x3120+120+80")

img <- 
  image_append(c(bb,ll), stack = F)

image_write(img, path = "plots/2corr2points.bb_0.01leg.png", format = "png")
image_write(bb, path = "plots/2corr2points.bb_0.01.png", format = "png")

ss <- magick::image_read("plots/2corr2points.m2_0.01.png")

aa <- magick::image_read("plots/2corr2points.m1_0.01.png")

ssf <- ss |>
  image_border(color = "white", geometry = "35x35") |>  # frame thickness
  image_border(color = "black", geometry = "3x3") |>
  image_border(color = "white", geometry = "40x10")

aaf <- aa |>
  image_border(color = "white", geometry = "35x35") |>  # frame thickness
  image_border(color = "black", geometry = "3x3") |>
  image_border(color = "white", geometry = "40x10")

pp <- image_append(c(aaf,ssf), stack = F)

l <- magick::image_read("plots/legend_onlym1.png")
ll <- l |>
  image_scale("70%") |>
  image_scale("x700%") |>
  image_crop(geometry = "200x3360+00+1200") |>
  image_border(color = "white", geometry = "90x300") |>
  image_annotate(
    text = "1.0",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "+0-1320"
  ) |>
  image_annotate(
    text = "0.8",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-880"
  ) |>
  image_annotate(
    text = "0.6",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-440"
  ) |>
  image_annotate(
    text = "0.4",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-00"
  ) |>
  image_annotate(
    text = "0.2",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0+440"
  ) |>
  image_crop("330x3120+120+80")

img <- 
  image_append(c(pp,ll), stack = F)

image_write(img, path = "plots/2corr2points_0.01.new.png", format = "png")

b <- pp |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+7
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+120-921
"
  ) |> #################################
image_annotate(
  text = "0.01",
  size = 30,
  color = "black",
  font = "Helvetica",
  #    strokewidth = 1.5,
  gravity = "west",      # top center
  location = "+1570+7
"
) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+320
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570+939
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-303
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-612
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "black",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1570-921
"
  ) 

bb <- b |>
  image_annotate(
    text = "0.5",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+7
"
  ) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+325+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+340-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+365-921
"
  ) 
####
####
####

bb <- bb |> 
  image_annotate(
    text = "0.5",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+7
"
  ) |>
  image_annotate(
    text = "0.3",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+320
"
  ) |>
  image_annotate(
    text = "0.2",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780+629
"
  ) |>
  image_annotate(
    text = "0.01",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1763+939
"
  ) |>
  image_annotate(
    text = "0.7",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780-303
"
  ) |>
  image_annotate(
    text = "0.8",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1780-612
"
  ) |>
  image_annotate(
    text = "1",
    size = 30,
    color = "red",
    font = "Helvetica",
    #    strokewidth = 1.5,
    gravity = "west",      # top center
    location = "+1803-921
"
  ) 


l <- magick::image_read("plots/legend_onlym1.png")
ll <- l |>
  image_scale("70%") |>
  image_scale("x700%") |>
  image_crop(geometry = "200x3360+00+1200") |>
  image_border(color = "white", geometry = "90x300") |>
  image_annotate(
    text = "1.0",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "+0-1320"
  ) |>
  image_annotate(
    text = "0.8",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-880"
  ) |>
  image_annotate(
    text = "0.6",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-440"
  ) |>
  image_annotate(
    text = "0.4",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0-00"
  ) |>
  image_annotate(
    text = "0.2",
    size = 60,
    color = "black",
    font = "Helvetica",
    gravity = "east",      # top center
    location = "-0+440"
  ) |>
  image_crop("330x3120+120+80")

img <- 
  image_append(c(bb,ll), stack = F)

image_write(img, path = "plots/3corr2points.bb_0.01leg.png", format = "png")
image_write(bb, path = "plots/2corr2points.bb_0.01.png", format = "png")









