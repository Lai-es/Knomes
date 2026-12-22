package Phylogeny;

import Input.FastaRecord;
import Phylogeny.DistanceMatrix.FlatMatrix;

import java.util.List;

import static Phylogeny.DistanceMatrix.reduceMatrix;

/** Implementation of BioNJ with midpoint-rooting
 * <p>
 *  Gascuel O. BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data.
 *  Mol Biol Evol. 1997 Jul;14(7):685-95. doi: 10.1093/oxfordjournals.molbev.a025808. PMID: 9254330.
 *
 *  @author Elias Riedling
 *  */
public class BioNJ extends NJ {

    /** Variance matrix V, kept index-aligned with the distance matrix. */
    private FlatMatrix variances;

    public BioNJ(boolean shouldRootTree) {
        super(shouldRootTree);
    }

    @Override
    public Node buildTree(FlatMatrix matrix, List<FastaRecord> taxa) {
        variances = FlatMatrix.deepCopy(matrix); // V starts as D
        return super.buildTree(matrix, taxa);
    }

    @Override
    protected double[] computeMergedDistances(FlatMatrix distances, int minI, int minJ, double lengthToI, double lengthToJ) {
        double lambda = computeLambda(minI, minJ);
        int newSize = distances.size() - 2;
        double[] mergedDistances = new double[newSize];
        double[] mergedVariances = new double[newSize];

        for (int x = 0, k = 0; x < distances.size(); x++) {
            if (x == minI || x == minJ) continue;
            mergedDistances[k] = ((distances.dist(x, minI) - lengthToI) * lambda) + ((distances.dist(x, minJ) - lengthToJ) * (1-lambda));
            mergedVariances[k] = (variances.dist(minI, x) * lambda) + (variances.dist(minJ, x) * (1-lambda)) - (lambda * (1-lambda) * variances.dist(minI, minJ));
            k++;
        }

        variances = reduceMatrix(variances, minI, minJ, mergedVariances);
        return mergedDistances;
    }

    /** Weight of cluster i versus cluster j, in [0, 1]. */
    private double computeLambda(int i, int j) {
        if (variances.dist(i, j) == 0) return 0.5;

        // sum V(j,x) - V(i,x) over all x except i and j
        double sum = 0;
        for (int x = 0; x < variances.size(); x++) {
            if (x == i || x == j) continue;
            sum += variances.dist(j, x) - variances.dist(i, x);
        }
        sum /= (2 * (variances.size()-2) * variances.dist(i, j));
        sum += 0.5;

        return Math.clamp(sum, 0, 1);
    }
}
