package PhylogenyTest;

import IO.FastaRecord;
import Phylogeny.DistanceMatrix;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/**
 * @author Anthropic Claude Sonnet 5.5
 */
class DistanceMatrixTest {

    private static final double DELTA = 1e-4;

    @TempDir
    Path tempDir;

    private final double[][] matrix = {
            {0.0,    0.12345, 0.5},
            {0.12345, 0.0,    0.25},
            {0.5,    0.25,    0.0}
    };

    private final List<FastaRecord> taxa =
            records("Homo_sapiens_neanderthalensis", "Pan_troglodytes", "Gorilla_gorilla");

    /** Wraps names in FastaRecords; the sequence is a dummy, only the name matters here. */
    private static List<FastaRecord> records(String... names) {
        return Arrays.stream(names).map(n -> new FastaRecord(n, "")).toList();
    }

    /** Parses everything after the 10-character name field into doubles. */
    private static double[] parseValues(String line) {
        String rest = line.substring(10).trim();
        if (rest.isEmpty()) {
            return new double[0];
        }
        return Arrays.stream(rest.split("\\s+")).mapToDouble(Double::parseDouble).toArray();
    }

    private List<String> writeAndRead(boolean lowerTriangle) throws IOException {
        Path file = tempDir.resolve("out.phy");
        DistanceMatrix.writePHYLIP(file.toString(), TestMatrices.of(matrix), taxa, lowerTriangle);
        return Files.readAllLines(file);
    }

    @Test
    void firstLineContainsNumberOfTaxa() throws IOException {
        List<String> lines = writeAndRead(false);
        assertEquals("3", lines.get(0).trim());
    }

    @Test
    void writesOneLinePerTaxaPlusHeader() throws IOException {
        List<String> lines = writeAndRead(false);
        assertEquals(taxa.size() + 1, lines.size());
    }

    @Test
    void namesAreTruncatedToTenCharacters() throws IOException {
        List<String> lines = writeAndRead(false);
        for (int i = 0; i < taxa.size(); i++) {
            assertEquals(taxa.get(i).getName().substring(0, 10), lines.get(i + 1).substring(0, 10));
        }
    }

    @Test
    void shortNamesArePaddedToTenCharacters() throws IOException {
        List<FastaRecord> shortTaxa = records("A", "B", "C");
        Path file = tempDir.resolve("short.phy");
        DistanceMatrix.writePHYLIP(file.toString(), TestMatrices.of(matrix), shortTaxa, false);

        List<String> lines = Files.readAllLines(file);
        assertTrue(lines.get(1).startsWith("A         ")); // "A" + 9 spaces
        assertEquals(0.12345, parseValues(lines.get(1))[1], DELTA);
    }

    @Test
    void fullMatrixContainsAllValues() throws IOException {
        List<String> lines = writeAndRead(false);
        for (int i = 0; i < matrix.length; i++) {
            double[] values = parseValues(lines.get(i + 1));
            assertArrayEquals(matrix[i], values, DELTA, "row " + i);
        }
    }

    @Test
    void lowerTriangleContainsOnlyEntriesBelowDiagonal() throws IOException {
        List<String> lines = writeAndRead(true);
        for (int i = 0; i < matrix.length; i++) {
            double[] values = parseValues(lines.get(i + 1));
            assertEquals(i, values.length, "row " + i);
            for (int j = 0; j < i; j++) {
                assertEquals(matrix[i][j], values[j], DELTA);
            }
        }
    }

    @Test
    void valuesAreRoundedToFiveSignificantDigits() throws IOException {
        double[][] m = {{0.0, 0.123456789}, {0.123456789, 0.0}};
        List<FastaRecord> t = records("Taxon_one_x", "Taxon_two_x");
        Path file = tempDir.resolve("round.phy");
        DistanceMatrix.writePHYLIP(file.toString(), TestMatrices.of(m), t, false);

        String row = Files.readAllLines(file).get(1);
        assertTrue(row.contains("0.1235"), row);
        assertFalse(row.contains("0.12356"), row);
    }

    @Test
    void parsesLowerTriangleAndTaxonNames() throws IOException {
        Path file = tempDir.resolve("lower.phy");
        DistanceMatrix.writePHYLIP(file.toString(), TestMatrices.of(matrix), taxa, true);

        DistanceMatrix.ParsedPHYLIP parsed = DistanceMatrix.parsePHYLIP(file.toString());
        assertEquals(taxa.size(), parsed.matrix().size());
        for (int i = 0; i < taxa.size(); i++) {
            assertEquals(taxa.get(i).getName().substring(0, 10), parsed.names().get(i));
            for (int j = 0; j < taxa.size(); j++) {
                assertEquals(matrix[i][j], parsed.matrix().dist(i, j), DELTA);
            }
        }
    }

    @Test
    void missingFileRaisesIOException() {
        assertThrows(IOException.class,
                () -> DistanceMatrix.parsePHYLIP(tempDir.resolve("missing.phy").toString()));
    }
}