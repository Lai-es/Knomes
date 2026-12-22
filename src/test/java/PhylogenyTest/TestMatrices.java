package PhylogenyTest;

import Phylogeny.DistanceMatrix.FlatMatrix;

/**
 * Test helper: keeps the test data readable as double[][] and converts it
 * to the flat float matrix (and back) at the call sites.
 * @author Anthropic Claude Sonnet 5.5
 */
final class TestMatrices {

    private TestMatrices() {
    }

    /** Copies the lower triangle of a symmetric double[][] into a flat matrix. */
    static FlatMatrix of(double[][] m) {
        int n = m.length;
        FlatMatrix flat = new FlatMatrix(n);
        for (int i = 1; i < n; i++) {
            for (int j = 0; j < i; j++) {
                if (m[i][j] != m[j][i]) {
                    throw new IllegalArgumentException("asymmetric test matrix at " + i + "," + j);
                }
                flat.set(i, j, m[i][j]);
            }
        }
        return flat;
    }

    /** Expands a flat matrix back to a full double[][] for comparisons. */
    static double[][] toArray(FlatMatrix flat) {
        int n = flat.size();
        double[][] m = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                m[i][j] = flat.dist(i, j);
            }
        }
        return m;
    }
}
