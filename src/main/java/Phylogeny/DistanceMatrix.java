package Phylogeny;

import Input.FastaRecord;
import Sketching.MashDistance;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.List;

/** Provides functionality to calculate a distance matrix between taxa, save the result in PHYLIP format,
 * and to search and modify the distance matrix in each UPGMA/NJ/SLC iteration
 * @author Elias Riedling
 */
public class DistanceMatrix {

    /** Stores only the lower triangle of the distance matrix as floats
     * @author Elias Riedling
     */
    public static class FlatMatrix {
        private final int n;
        private final float[] data;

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
        public double get(int i, int j) {
            if (i == j) {
                return 0.0;
            }
            return data[index(i, j)];
        }

        /** sets the value of the matrix of the cell (i, j) */
        public void set(int i, int j, double value) {
            if (i == j) {
                return; // diagonal is always 0
            }
            data[index(i, j)] = (float) value;
        }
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
                    line.append(" ").append(roundTo5SignificantDigits(matrix.get(i, j)));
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
        System.out.println("Calculating the mash-distances for the " + numberTaxa + " inputs...");

        // fill the distance matrix
        for (int row = 0; row < numberTaxa; row++) {
            for (int col = 0; col < numberTaxa; col++) {
                if (row == col || matrix.get(row, col) > 0) continue; //distances between same taxa are 0 or already filled lower triangle

                double distance = MashDistance.compare(taxa.get(row).getSequence(), taxa.get(col).getSequence()).distance(); //wire it into the mash distance calculation
                matrix.set(row, col, distance);
            }
        }

        return matrix;
    }

    private static final DecimalFormat df = new DecimalFormat("#.####");

    /** rounds a double to 5 significant digits overall */
    private static String roundTo5SignificantDigits(double number) {
        return df.format(number);
    }

    /** reduces and permutates a symmetric distance matrix, deleting two specified row and column indices and
     * appending one new row/column at the end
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
                result.set(row, col, originalMatrix.get(i, j));
                col++;
            }
            result.set(row, lastResultIndex, appendage[row]);
            row++;
        }

        return result;
    }

    public record MinMatrixResult(int minI, int minJ, double minDist) {}

    /** Searches the upper triangle of a symmetric matrix to get the indices and value of the smallest value */
    public static MinMatrixResult searchDistanceMatrix(FlatMatrix workingMatrix) {
        int minI = -1, minJ = -1;
        double minDist = Double.POSITIVE_INFINITY;
        for (int i = 0; i < workingMatrix.size(); i++) {
            for (int j = i+1; j < workingMatrix.size(); j++) {//scan only the upper triangle
                if (workingMatrix.get(i, j) < minDist) {
                    minDist = workingMatrix.get(i, j);
                    minI = i;
                    minJ = j;
                }
            }
        }
        return new MinMatrixResult(minI, minJ, minDist);
    }
}
