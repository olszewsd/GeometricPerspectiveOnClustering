  k <- c(  19,   21,   23,   25,   27,   29,   31,   33,   35,   37)
dunn <- c(13.2, 13.7, 14.3, 14.2, 15.2, 15.3, 15.2, 15.5, 14.9, 14.3)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(13, 16),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for parking dataset")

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