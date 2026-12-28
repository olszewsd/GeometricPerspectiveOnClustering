  k <- c(  23,   25,   27,   29,   31,   33,   35,   37,   39,   41)
dunn <- c(4.9, 6.1, 7.3, 7.4, 6.1, 6.1, 6.1, 6.1, 3.7, 3.6)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(3.5, 7.5),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for basketball dataset")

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
