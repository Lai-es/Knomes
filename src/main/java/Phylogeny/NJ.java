package Phylogeny;

import IO.FastaRecord;

import java.util.ArrayList;
import java.util.List;

import static Phylogeny.DistanceMatrix.reduceMatrix;
import Phylogeny.DistanceMatrix.FlatMatrix;

/** Implementation of the Neighbor-Joining algorithm with midpoint-rooting
 * <p>
 *  N Saitou, M Nei, The neighbor-joining method: a new method for reconstructing phylogenetic trees.,
 *  Molecular Biology and Evolution, Volume 4, Issue 4, Jul 1987, Pages 406–425, <a href="https://doi.org/10.1093/oxfordjournals.molbev.a040454">...</a>
 * @author Elias Riedling
 */
public class NJ extends AgglomerativeTreeBuilder {

    private final boolean shouldRootTree;

    public static class NJNode extends Node {

        /** Leaf constructor. */
        public NJNode(String label) {
            super(label);
        }

        /** Internal node constructor: joins i and j with their computed branch lengths. */
        public NJNode(NJNode i, NJNode j, double lengthToI, double lengthToJ) {
            super(null);
            connect(this, i, lengthToI);
            connect(this, j, lengthToJ);
        }
    }

    public NJ(boolean shouldRootTree) {
        this.shouldRootTree = shouldRootTree;
    }

    @Override
    public Node buildTree(FlatMatrix matrix, List<FastaRecord> taxa) {
        if (taxa.size() == 1) return new Node(taxa.getFirst().getName());

        long startTime = System.nanoTime();
        System.out.print("\tInitializing Clusters... ");
        // Active clusters, same order as the rows/columns of the working matrix
        List<NJNode> clusters = initializeClusters(taxa, NJNode::new);

        System.out.println(formatDuration(System.nanoTime() - startTime));

        FlatMatrix distanceMatrix = matrix;

        super.startTimers();//start timers for the merges

        while (clusters.size() > 2) {
            // 1. Calculate the r-values for every taxon: r(i) = sum_a D(a,i)/(clusterSize-2)
            ArrayList<Double> rValues = new ArrayList<>(clusters.size());
            for (int i = 0; i < clusters.size(); i++) {
                double rowSum = 0;
                for (int j = 0; j < clusters.size(); j++) {
                    rowSum += distanceMatrix.dist(i, j);
                }
                rValues.add(i, rowSum/(clusters.size()-2));
            }

            // 2. Find the pair (i, j) minimizing N(i, j) = D(i, j)-(r(i)+r(j))
            int minI = -1, minJ = -1;
            double minDist = Double.POSITIVE_INFINITY;
            for (int i = 0; i < distanceMatrix.size(); i++) {
                for (int j = i+1; j < distanceMatrix.size(); j++) {//scan only the upper triangle
                    double dist = distanceMatrix.dist(i, j) - (rValues.get(i)+rValues.get(j));
                    if (dist < minDist) {
                        minDist = dist;
                        minI = i;
                        minJ = j;
                    }
                }
            }

            // 3. Create the parent node u and calculate the distances to the childs
            // Distance to i: L(i, u) = D(i, j)/2 + (r(i)-r(j))/2
            // Distance to j: L(j, u) = D(i, j) - L(i, u)
            NJNode a = clusters.get(minI);
            NJNode b = clusters.get(minJ);
            double minDistance = distanceMatrix.dist(minI, minJ);
            double lengthToI = minDistance/2 + (rValues.get(minI)-rValues.get(minJ))/2;
            NJNode merged = new NJNode(a, b, lengthToI, minDistance-lengthToI);

            // 4. Update the distances of every node to the new node "merged"
            double[] mergedDistances = computeMergedDistances(distanceMatrix, minI, minJ, lengthToI, minDistance - lengthToI);

            // 5. Update the working matrix and the cluster list
            //    (remove i and j, append merged and its new row/column at the end)
            distanceMatrix = reduceMatrix(distanceMatrix, minI, minJ, mergedDistances);
            updateClusters(clusters, minJ, minI, merged, taxa.size(), 3);
        }
        // Join the last two clusters and root the tree if wanted
        Node.connect(clusters.getFirst(), clusters.getLast(), distanceMatrix.dist(0, 1));
        if (this.shouldRootTree) {
            return MidpointRooting.midpointRoot(clusters.getFirst());
        } else return clusters.getLast();
    }

    /** Computes the distances from the new node u to all remaining clusters. */
    protected double[] computeMergedDistances(FlatMatrix distances, int minI, int minJ, double lengthToI, double lengthToJ) {
        double minDistance = distances.dist(minI, minJ);
        double[] merged = new double[distances.size() - 2];

        //Update the distances to new node u: D(x, u) = (D(x, i)+D(x, j)-D(i, j))/2
        for (int x = 0, k = 0; x < distances.size(); x++) {
            if (x == minI || x == minJ) continue;
            merged[k++] = (distances.dist(x, minI) + distances.dist(x, minJ) - minDistance) / 2;
        }
        return merged;
    }
}
