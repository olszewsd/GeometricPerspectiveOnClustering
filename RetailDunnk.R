  k <- c(  20,   22,   24,   26,   28,   30,   32,   34,   36,   38)
dunn <- c(5.8,  6.1,  6.4,  7.2,  7.6,  7.6,  7.6,  6.9,  6.7,  6.7)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(5.5, 8),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for retail dataset")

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