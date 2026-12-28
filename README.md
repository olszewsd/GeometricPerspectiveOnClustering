Implementation of Riemannian DBSCAN:

1.) FitRBF.R -- models a manifold using Radial Basis Functions (RBFs) to subsequently approximate the Riemann metric tensor.

2.) gRBF.R -- approximates the Riemann metric tensor using RBFs fitting.

3.) ChristoffelSymbol -- calculates the Christoffel symbols based on the Riemann metric tensor to subsequently obtain the Ricci scalar curvature.

4.) RicciScalarCurvature.R -- calculates the Ricci scalar curvature as the trace of the Ricci curvature tensor being a simplification of the Riemann curvature tensor.

Implementation of geodesic DBSCAN:

5.) r2Coefficient.R -- calculates the standard linear statistical coefficient of determination of the Euclidean distance matrix against the geodesic distance matrix of a given dataset.

Both implementations finally use:

6.) GeometricDBSCAN.R -- DBSCAN with epsilon set on the basis of the k-NN graph inclusing the curvature. If the curvature is computed using the Riemannian--Ricci approach, one obtains the Riemannian DBSCAN version, and if the curvature is computed on the basis of the geodesic curvature estimation, one obtains the geodesic DBSCAN method. In other words, GeometricDBSCAN.R script switches between Riemannian and geodesic DBSCAN depending on the choice of the curvature estimation technique.

Implementation of modern clustering reference methods:

7.) RSCClustering.R -- implements the Randomized discrete Sequence Clustering (RSC) algorithm (model-based clustering concept).

8.) DPCClustering -- implements the Density Peak Clutering (DPC) algorithm (density-based clustering concept).

9.) SNNDPCClustering.R -- implements the Shared-Nearest-Neighbor-Density-Peak-Clustering (SNN-DPC) algorithm (improvement of the DPC algorithm).

Prediction of Gaussian-Mixture-Model-based (GMM-based) clustering suitability:

10.) assessGMMSuitability.R -- evaluates the suitability of a given dataset for GMM fitting.

Plots of Dunn index versus the number of neighbors k in the k-NN graph:

{DatasetName}Dunnk.R -- the script drawing the graphs of the Dunn index as a function of k.

Experimental research:

Experiements.R -- experimental evaluations on a given dataset with a possibility to include an external clustering method from an R script, e.g., any modern clustering method or the Riemannian and geodesic DBSCAN algorithms. After clustering, the data is projected onto a two-dimensional space using the t-SNE dimensionality reduction method, and the clustering results are visualized. The values of the Adjusted Mutual Information (AMI) and the Dunn index are reported. The AMI and Dunn index values are computed fot the clustering in the original data space -- before dimensionality reduction.

ExperimentsOptional.R -- optional experiments.
