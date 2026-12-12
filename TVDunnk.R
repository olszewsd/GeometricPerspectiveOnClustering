  k <- c(  28,   30,   32,   34,   36,   38,   40,   42,   44,   46)
dunn <- c(3.9,  3.6,  9.1,  7.7,  9.4, 16.1, 16.1, 10.0,  9.6,  5.3)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(0, 17),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for TV news dataset")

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