  k <- c(  34,   36,   38,   40,   42,   44,   46,   48,   50,   52)
#dunn <- c(7.5,  7.5,  7.5, 11.1, 11.4, 11.6, 20.0, 23.1, 17.0, 12.9)
dunn <- c(2.5,  2.5,  2.5, 4.1, 4.4, 4.6, 9.8, 12.9, 6.8, 2.7)

plot(k, dunn,
     type = "b",
     pch = 19,
     lwd = 2,
     col = "blue",
     #ylim = c(7.0, 23.5),
     ylim = c(2, 13.5),
     xlab = "k",
     ylab = "Dunn index for geodesic DBSCAN [x 10^-2]",
     main = "Selecting k for letters dataset")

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
