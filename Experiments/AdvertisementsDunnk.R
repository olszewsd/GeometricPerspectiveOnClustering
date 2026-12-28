  k <- c(  27,   29,   31,   33,   35,   37,   39,   41,   43,   45)
dunn <- c(2.8, 3.1, 3.2, 3.8, 3.0, 3.8, 4.4, 4.7, 3.8, 3.7)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(2.5, 5),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for advetisements dataset")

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
