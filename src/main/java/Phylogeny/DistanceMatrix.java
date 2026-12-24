package Phylogeny;

import IO.FastaRecord;
import Sketching.MashDistance;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.List;

/** Provides functionality to calculate a distance matrix between taxa, save the result in PHYLIP format,
 * and to search and modify the distance matrix in each UPGMA/NJ/SLC iteration
 * @author Elias Riedling
 */
public class DistanceMatrix {

    /** Stores only the lower triangle of the distance matrix as floats for at most 65_536 taxa.
     * Additionally keeps a row-minimum cache over the upper triangle (columns j > i) of each row i,
     * which is built lazily on the first search and carried over by {@link #reduceMatrix}.
     * @author Elias Riedling
     */
    public static class FlatMatrix {
        private final int n;
        private final float[] data;

        /** rowMinDist[i] = smallest value in row i among columns j > i (+infinity if there is none) */
        private float[] rowMinDist;
        /** rowMinJ[i] = column of that smallest value (the first one on ties), -1 if there is none */
        private int[] rowMinJ;

        /** initializes the matrix for {@code n} taxa */
        public FlatMatrix(int n) {
            long size = (long) n * (n - 1) / 2;
            if (size > Integer.MAX_VALUE - 8) { //-8 to save some room for the JVM headers
                throw new IllegalArgumentException(
                        "Input consists of too many genes: " + n + ", could not allocate enough memory");
            }
            this.n = n;
            this.data = new float[(int) size];
        }

        public int size() {
            return n;
        }

        /** Maps the pair (i, j) to a position in the flat array (lower triangle, i != j) */
        private int index(int i, int j) {
            if (i < j) {
                int tmp = i;
                i = j;
                j = tmp;
            }
            return (int) ((long) i * (i - 1) / 2 + j);
        }

        /** gets the value of the matrix of the cell (i, j) */
        public double dist(int i, int j) {
            if (i == j) {
                return 0.0;
            }
            return data[index(i, j)];
        }

        /** sets the value of the matrix of the cell (i, j); invalidates the row-minimum cache */
        public void set(int i, int j, double value) {
            if (i == j) {
                return; // diagonal is always 0
            }
            data[index(i, j)] = (float) value;

            // any direct modification makes the cache untrustworthy
            rowMinDist = null;
            rowMinJ = null;
        }

        /** returns a deep copy of the input matrix */
        public static FlatMatrix deepCopy(FlatMatrix matrix) {
            FlatMatrix result = new FlatMatrix(matrix.n);
            System.arraycopy(matrix.data, 0, result.data, 0, matrix.data.length);
            return result;
        }

        // ---------------- row-minimum cache ----------------

        /** Recomputes the cache entry of a single row by scanning its upper triangle (O(n)) */
        private void computeRowMin(int i) {
            float best = Float.POSITIVE_INFINITY;
            int bestJ = -1;
            for (int j = i + 1; j < n; j++) {
                float v = data[index(i, j)];
                if (v < best) {
                    best = v;
                    bestJ = j;
                }
            }
            rowMinDist[i] = best;
            rowMinJ[i] = bestJ;
        }

        /** Builds the cache from scratch if it does not exist yet (O(n^2), only needed once) */
        private void ensureCache() {
            if (rowMinDist != null) return;
            rowMinDist = new float[n];
            rowMinJ = new int[n];
            for (int i = 0; i < n; i++) {
                computeRowMin(i);
            }
        }

        /** Derives this matrix's cache from the cache of the matrix it was reduced from.
         * Must be called after all values of this matrix have been filled in.
         * Layout of the reduced matrix: kept rows in their original order, new cluster as last row/column.
         */
        private void inheritCache(FlatMatrix old, int removed1, int removed2) {
            int lo = Math.min(removed1, removed2);
            int hi = Math.max(removed1, removed2);
            int last = n - 1; // index of the appended row/column

            rowMinDist = new float[n];
            rowMinJ = new int[n];

            int row = 0; // row index in the new matrix
            for (int i = 0; i < old.n; i++) {
                if (i == lo || i == hi) continue;

                int oldJ = old.rowMinJ[i];
                if (oldJ >= 0 && oldJ != lo && oldJ != hi) {
                    // cached minimum is still in the matrix: it stays the minimum of the kept columns
                    rowMinDist[row] = old.rowMinDist[i];
                    rowMinJ[row] = oldJ - (oldJ > hi ? 2 : (oldJ > lo ? 1 : 0)); // shift for removed columns
                    // the new column is the only one that can beat it (strict < keeps the first-minimum rule)
                    float appended = (float) dist(row, last);
                    if (appended < rowMinDist[row]) {
                        rowMinDist[row] = appended;
                        rowMinJ[row] = last;
                    }
                } else {
                    // the cached minimum was one of the merged clusters (or the row had none): rescan this row
                    computeRowMin(row);
                }
                row++;
            }

            // the appended row is the last one and has no upper-triangle entries
            rowMinDist[last] = Float.POSITIVE_INFINITY;
            rowMinJ[last] = -1;
        }
    }

    /** A parsed PHYLIP matrix and its taxon names. */
    public record ParsedPHYLIP(FlatMatrix matrix, List<String> names) {
        public ParsedPHYLIP {
            names = List.copyOf(names);
        }
    }

    /** Reads a the lower triangle of a PHYLIP distance matrix and its taxon names.
     * @param location the file location of the PHYLIP matrix
     * @return the parsed matrix and names
     * @throws IOException if the file cannot be read
     * @throws IllegalArgumentException if the file is not a lower-triangular PHYLIP distance matrix
     */
    public static ParsedPHYLIP parsePHYLIP(String location) throws IOException {
        System.out.println("Parsing the provided PHYLIP matrix at " + location + "...");

        List<String> lines = Files.readAllLines(Path.of(location));
        if (lines.isEmpty()) {
            throw new IllegalArgumentException("PHYLIP: File is empty");
        }

        int taxaCount;
        try {
            taxaCount = Integer.parseInt(lines.get(0).trim());
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("PHYLIP: First line must contain the number of taxa", e);
        }
        if (taxaCount < 1) {
            throw new IllegalArgumentException("PHYLIP: Number of taxa must be positive");
        }

        int end = lines.size();
        while (end > 1 && lines.get(end - 1).trim().isEmpty()) {
            end--;
        }
        if (end != taxaCount + 1) {
            throw new IllegalArgumentException("PHYLIP: Expected " + taxaCount + " taxa rows, found " + (end - 1));
        }

        FlatMatrix matrix = new FlatMatrix(taxaCount);
        List<String> names = new ArrayList<>(taxaCount);
        for (int i = 0; i < taxaCount; i++) {
            String line = lines.get(i + 1);
            if (line.length() < 10) {
                throw new IllegalArgumentException("PHYLIP: Invalid taxon name on row " + (i + 1));
            }
            String name = line.substring(0, 10).trim();
            if (name.isEmpty()) {
                throw new IllegalArgumentException("PHYLIP: Invalid taxon name on row " + (i + 1));
            }
            names.add(name);

            String valuesText = line.substring(10).trim();

            if (i > 1 && valuesText.isEmpty()) throw new IllegalArgumentException("PHYLIP: Row " + (i+1) + " is empty");

            String[] values = valuesText.split("\\s+");

            for (int j = 0; j < i; j++) {
                double distance;
                try {
                    distance = Double.parseDouble(values[j]);
                } catch (NumberFormatException e) {
                    throw new IllegalArgumentException(
                            "PHYLIP: Invalid distance on row " + (i + 1) + ": " + values[j], e);
                }
                if (!Double.isFinite(distance) || distance < 0) {
                    throw new IllegalArgumentException("PHYLIP: Distances must be finite and non-negative");
                }
                matrix.set(i, j, distance);
            }
        }
        return new ParsedPHYLIP(matrix, names);
    }

    /** Writes a distance matrix in PHYLIP-format to disk at the specified location
     * @param location      the file location where the PHYLIP matrix should be saved
     * @param matrix        the calculated distance matrix
     * @param taxa          parsed taxa to get the names
     * @param lowerTriangle if the PHYLIP-matrix should only use a lower triangle
     */
    public static void writePHYLIP(String location, FlatMatrix matrix, List<FastaRecord> taxa, boolean lowerTriangle) {
        if (matrix.size() != taxa.size()) throw new IllegalArgumentException("PHYLIP: Tried supplying a distance matrix and taxa-list of unequal length");
        try (BufferedWriter writer = new BufferedWriter(new FileWriter(location))) {
            writer.write(String.valueOf(matrix.size())); //first line: number taxa, nothing else
            for (int i = 0; i < taxa.size(); i++) {
                StringBuilder line = new StringBuilder();
                String name = String.format("%-10s", taxa.get(i).getName()).substring(0, 10); //truncate to the first ten characters and pad to the right
                line.append(name);
                //write distances to other taxa (same row in matrix)
                for (int j = 0; j < (lowerTriangle ? i : matrix.size()); j++) { //ternary to check how many columns should be written
                    line.append(" ").append(roundTo5SignificantDigits(matrix.dist(i, j)));
                }
                writer.newLine();
                writer.write(line.toString());
            }
        } catch (IOException e) {
            //maybe implement a catch so a half-written file is not left behind later...
            System.out.println("Error occurred when writing the PHYLIP-matrix to disk");
        }
    }

    public static FlatMatrix calculateDistanceMatrix(List<FastaRecord> taxa) {
        int numberTaxa = taxa.size();
        FlatMatrix matrix = new FlatMatrix(taxa.size());

        long startTime = System.nanoTime(); //start the timer

        System.out.print("Calculating the mash-distances for the " + numberTaxa + " inputs...");

        // fill the distance matrix
        for (int row = 0; row < numberTaxa; row++) {
            for (int col = 0; col < numberTaxa; col++) {
                if (row == col || matrix.dist(row, col) > 0) continue; //distances between same taxa are 0 or already filled lower triangle

                double distance = MashDistance.compare(taxa.get(row).getSequence(), taxa.get(col).getSequence()).distance(); //wire it into the mash distance calculation
                matrix.set(row, col, distance);
            }
        }
        System.out.println(AgglomerativeTreeBuilder.formatDuration(System.nanoTime()-startTime));

        return matrix;
    }

    private static final DecimalFormat df = new DecimalFormat("#.####");

    /** rounds a double to 5 significant digits overall */
    private static String roundTo5SignificantDigits(double number) {
        return df.format(number);
    }

    /** reduces and permutates a symmetric distance matrix, deleting two specified row and column indices and
     * appending one new row/column at the end. If the input matrix already has a row-minimum cache
     * (i.e. {@link #searchDistanceMatrix} was called on it), the cache is carried over to the result.
     *
     * @param originalMatrix the input matrix
     * @param indexToRemove1 first row/column index to remove
     * @param indexToRemove2 second row/column index to remove
     * @param appendage      data with the same length as the reduced matrix to append as the last row and column
     * @return the permutated matrix
     */
    public static FlatMatrix reduceMatrix(FlatMatrix originalMatrix, int indexToRemove1, int indexToRemove2, double[] appendage) {
        int dims = originalMatrix.size();

        // Create new matrix with reduced dimensions
        FlatMatrix result = new FlatMatrix(dims-1);
        int lastResultIndex = result.size()-1;

        //copy the elements from the old matrix, skipping rows and columns which should be removed
        for (int i = 0, row = 0; i < dims; i++) {
            if (i == indexToRemove1 || i == indexToRemove2) continue;
            for (int j = 0, col = 0; j < i; j++) {
                if (j == indexToRemove1 || j == indexToRemove2) continue;
                result.set(row, col, originalMatrix.dist(i, j));
                col++;
            }
            result.set(row, lastResultIndex, appendage[row]);
            row++;
        }

        // all values are in place: derive the row-minimum cache (must come after the set() calls, which reset it)
        if (originalMatrix.rowMinDist != null) {
            result.inheritCache(originalMatrix, indexToRemove1, indexToRemove2);
        }

        return result;
    }

    public record MinMatrixResult(int minI, int minJ, double minDist) {}

    /** Gets the indices and value of the smallest value in the upper triangle of a symmetric matrix.
     * Uses the row-minimum cache, so a call only scans one value per row (O(n)) instead of the whole triangle (O(n^2)).
     */
    public static MinMatrixResult searchDistanceMatrix(FlatMatrix workingMatrix) {
        workingMatrix.ensureCache(); // full scan only on the first call, afterwards reduceMatrix keeps it up to date

        int minI = -1;
        double minDist = Double.POSITIVE_INFINITY;
        for (int i = 0; i < workingMatrix.size(); i++) {
            if (workingMatrix.rowMinDist[i] < minDist) {
                minDist = workingMatrix.rowMinDist[i];
                minI = i;
            }
        }
        if (minI == -1) {
            return new MinMatrixResult(-1, -1, Double.POSITIVE_INFINITY);
        }
        return new MinMatrixResult(minI, workingMatrix.rowMinJ[minI], minDist);
    }
}