  k <- c(  29,   31,   33,   35,   37,   39,   41,   43,   45,   47)
dunn <- c(1.7,  1.8,  1.9,  2.9,  3.6,  3.9,  4.2,  4.0,  3.8,  2.7)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(1.5, 4.5),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for drive diagnosis dataset")

grid()

best <- which.max(dunn)

points(k[best], dunn[best],
       pch = 19,
       col = "red",
       cex = 1.5)

text(k[best], dunn[best],
     labels = paste("Optimal k =", k[best]),
     pos = 3,
     col = "red")
