package Phylogeny;

import Input.FastaRecord;

import java.util.ArrayList;
import java.util.List;

import static Phylogeny.DistanceMatrix.reduceMatrix;
import Phylogeny.DistanceMatrix.FlatMatrix;

/** Implementation of the Neighbor-Joining algorithm with midpoint-rooting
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

        // Active clusters, same order as the rows/columns of the working matrix
        List<NJNode> clusters = initializeClusters(taxa, NJNode::new);

        FlatMatrix distanceMatrix = matrix;

        super.startTimers();//start timers for the merges

        while (clusters.size() > 2) {
            // 1. Calculate the r-values for every taxon: r(i) = sum_a D(a,i)/(clusterSize-2)
            ArrayList<Double> rValues = new ArrayList<>(clusters.size());
            for (int i = 0; i < clusters.size(); i++) {
                double rowSum = 0;
                for (int j = 0; j < clusters.size(); j++) {
                    rowSum += distanceMatrix.get(i, j);
                }
                rValues.add(i, rowSum/(clusters.size()-2));
            }

            // 2. Find the pair (i, j) minimizing N(i, j) = D(i, j)-(r(i)+r(j))
            int minI = -1, minJ = -1;
            double minDist = Double.POSITIVE_INFINITY;
            for (int i = 0; i < distanceMatrix.size(); i++) {
                for (int j = i+1; j < distanceMatrix.size(); j++) {//scan only the upper triangle
                    double dist = distanceMatrix.get(i, j) - (rValues.get(i)+rValues.get(j));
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
            double minDistance = distanceMatrix.get(minI, minJ);
            double lengthToI = minDistance/2 + (rValues.get(minI)-rValues.get(minJ))/2;
            NJNode merged = new NJNode(a, b, lengthToI, minDistance-lengthToI);

            // 4. Update the distances to u: D(x, u) = (D(x, i)+D(x, j)-D(i, j))/2
            double[] mergedDistances = new double[distanceMatrix.size()-2];
            for (int i = 0, counter = 0; i < distanceMatrix.size(); i++) {
                if (i == minI || i == minJ) continue;
                mergedDistances[counter] = (distanceMatrix.get(i, minI)+distanceMatrix.get(i, minJ)-minDistance)/2;
                counter++;
            }

            // 5. Update the working matrix and the cluster list
            //    (remove i and j, append merged and its new row/column at the end)
            distanceMatrix = reduceMatrix(distanceMatrix, minI, minJ, mergedDistances);
            updateClusters(clusters, minJ, minI, merged, taxa.size(), 3);
        }
        // Join the last two clusters and root the tree if wanted
        Node.connect(clusters.getFirst(), clusters.getLast(), distanceMatrix.get(0, 1));
        if (this.shouldRootTree) {
            return MidpointRooting.midpointRoot(clusters.getFirst());
        } else return clusters.getLast();
    }
}
