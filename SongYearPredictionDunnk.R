  k <- c(  20,   22,   24,   26,   28,   30,   32,   34,   36,   38)
dunn <- c(32.1, 42.8, 48.0, 53.4, 50.2, 44.1, 35.9, 34.5, 32.3, 26.0)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     ylim = c(25, 55),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for song year prediction dataset")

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