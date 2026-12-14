package Phylogeny;

import Input.FastaRecord;
import Kmers.Kmers;
import Sketching.MashDistance;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.text.DecimalFormat;
import java.util.List;

/** Provides functionality to calculate a distance matrix between taxa, save the result in PHYLIP format,
 * and to search and modify the distance matrix in each UPGMA/NJ/SLC iteration
 * @author Elias Riedling
 */
public class DistanceMatrix {

    /** Writes a distance matrix in PHYLIP-format to disk at the specified location
     * @param location      the file location where the PHYLIP matrix should be saved
     * @param matrix        the calculated distance matrix
     * @param taxa          parsed taxa to get the names
     * @param lowerTriangle if the PHYLIP-matrix should only use a lower triangle
     */
    public static void writePHYLIP(String location, double[][] matrix, List<FastaRecord> taxa, boolean lowerTriangle) {
        if (matrix.length != taxa.size()) throw new IllegalArgumentException("Tried supplying a distance matrix and taxa-list of unequal length");
        try (BufferedWriter writer = new BufferedWriter(new FileWriter(location))) {
            writer.write(String.valueOf(matrix.length)); //first line: number taxa, nothing else
            for (int i = 0; i < taxa.size(); i++) {
                StringBuilder line = new StringBuilder();
                String name = String.format("%-10s", taxa.get(i).getName()).substring(0, 10); //truncate to the first ten characters and pad to the right
                line.append(name);
                //write distances to other taxa (same row in matrix)
                for (int j = 0; j < (lowerTriangle ? i : matrix[i].length); j++) { //ternary to check how many columns should be written
                    line.append(" ").append(roundTo5SignificantDigits(matrix[i][j]));
                }
                writer.newLine();
                writer.write(line.toString());
            }
        } catch (IOException e) {
            //maybe implement a catch so a half-writted file is not left behind later...
            e.printStackTrace();
        }
    }

    public static double[][] calculateDistanceMatrix(List<FastaRecord> taxa) {
        int numberTaxa = taxa.size();
        double[][] matrix = new double[numberTaxa][numberTaxa];

        // fill the distance matrix
        for (int row = 0; row < numberTaxa; row++) {
            for (int col = 0; col < numberTaxa; col++) {
                if (row == col || matrix[row][col] > 0) continue; //distances between same taxa are 0 or already filled lower triangle

                double distance = MashDistance.compare(taxa.get(row).getSequence(), taxa.get(col).getSequence()).distance(); //wire it into the mash distance calculation
                matrix[row][col] = distance;
                matrix[col][row] = distance;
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
    public static double[][] reduceMatrix(double[][] originalMatrix, int indexToRemove1, int indexToRemove2, double[] appendage) {
        int dims = originalMatrix.length;

        // Create new matrix with reduced dimensions
        double[][] result = new double[dims - 1][dims - 1];
        int lastResultIndex = result.length-1;

        //copy the elements from the old matrix, skipping rows and columns which should be removed
        for (int i = 0, row = 0; i < dims; i++) {
            if (i == indexToRemove1 || i == indexToRemove2) continue;
            for (int j = 0, col = 0; j < dims; j++) {
                if (j == indexToRemove1 || j == indexToRemove2) continue;
                result[row][col] = originalMatrix[i][j];
                col++;
            }
            result[row][lastResultIndex] = appendage[row];
            row++;
        }
        System.arraycopy(appendage, 0, result[lastResultIndex], 0, appendage.length);

        return result;
    }

    public record MinMatrixResult(int minI, int minJ, double minDist) {}

    /** Searches the upper triangle of a symmetric matrix to get the indices and value of the smallest value */
    public static MinMatrixResult searchDistanceMatrix(double[][] workingMatrix) {
        int minI = -1, minJ = -1;
        double minDist = Double.POSITIVE_INFINITY;
        for (int i = 0; i < workingMatrix.length; i++) {
            for (int j = i+1; j < workingMatrix[i].length; j++) {//scan only the upper triangle
                if (workingMatrix[i][j] < minDist) {
                    minDist = workingMatrix[i][j];
                    minI = i;
                    minJ = j;
                }
            }
        }
        return new MinMatrixResult(minI, minJ, minDist);
    }
}
