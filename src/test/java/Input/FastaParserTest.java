package Input;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import java.nio.charset.StandardCharsets;

import static org.junit.jupiter.api.Assertions.*;

public class FastaParserTest {

    @TempDir
    Path tempDir;

    @Test
    public void testFastaRecord() {

        FastaRecord record = new FastaRecord("Genome1", "ATGC");

        assertEquals("Genome1", record.getName());
        assertEquals("ATGC", record.getSequence());
        assertEquals(4, record.getLength());
    }

    @Test
    public void testSingleRecord() throws IOException {

        Path file = tempDir.resolve("single.fasta");

        Files.writeString(file, ">Genome1\nATGC\n");

        List<FastaRecord> records = Input.readFasta(file.toString());

        assertEquals(1, records.size());
        assertEquals("Genome1", records.get(0).getName());
        assertEquals("ATGC", records.get(0).getSequence());
        assertEquals(4, records.get(0).getLength());
    }

    @Test
    public void testMultilineSequence() throws IOException {

        Path file = tempDir.resolve("multiline.fasta");

        Files.writeString(file, ">Genome1\nATGCAT\nGCTA\n");

        List<FastaRecord> records = Input.readFasta(file.toString());

        assertEquals(1, records.size());
        assertEquals("ATGCATGCTA", records.get(0).getSequence());
        assertEquals(10, records.get(0).getLength());
    }

    @Test
    public void testMultipleRecords() throws IOException {

        Path file = tempDir.resolve("multiple.fasta");

        Files.writeString(file,
                ">Genome1\nATGCAT\nGCTA\n>Genome2\nTTAGGC\n");

        List<FastaRecord> records = Input.readFasta(file.toString());

        assertEquals(2, records.size());

        assertEquals("Genome1", records.get(0).getName());
        assertEquals("ATGCATGCTA", records.get(0).getSequence());
        assertEquals(10, records.get(0).getLength());

        assertEquals("Genome2", records.get(1).getName());
        assertEquals("TTAGGC", records.get(1).getSequence());
        assertEquals(6, records.get(1).getLength());
    }

    @Test
    public void testGzipFasta() throws IOException {

        Path file = tempDir.resolve("compressed.fasta.gz");

        String content = ">Genome1\nATGCAT\nGCTA\n>Genome2\nTTAGGC\n";

        try (GZIPOutputStream gzip =
                     new GZIPOutputStream(Files.newOutputStream(file))) {

            gzip.write(content.getBytes(StandardCharsets.UTF_8));
        }

        List<FastaRecord> records = Input.readFasta(file.toString());

        assertEquals(2, records.size());

        assertEquals("Genome1", records.get(0).getName());
        assertEquals("ATGCATGCTA", records.get(0).getSequence());
        assertEquals(10, records.get(0).getLength());

        assertEquals("Genome2", records.get(1).getName());
        assertEquals("TTAGGC", records.get(1).getSequence());
        assertEquals(6, records.get(1).getLength());
    }

    @Test
    public void testMissingHeader() throws IOException {

        Path file = tempDir.resolve("missingHeader.fasta");

        Files.writeString(file, "ATGCAT\nGCTA\n");

        IOException exception = assertThrows(
                IOException.class,
                () -> Input.readFasta(file.toString())
        );

        assertEquals(
                "Sequence found before FASTA header",
                exception.getMessage()
        );
    }

    @Test
    public void testEmptyHeader() throws IOException {

        Path file = tempDir.resolve("emptyHeader.fasta");

        Files.writeString(file, ">\nATGCAT\n");

        IOException exception = assertThrows(
                IOException.class,
                () -> Input.readFasta(file.toString())
        );

        assertEquals("Empty FASTA header", exception.getMessage());
    }

    @Test
    public void testEmptyLines() throws IOException {

        Path file = tempDir.resolve("emptyLines.fasta");

        Files.writeString(file,
                ">Genome1\n\nATGCAT\n\nGCTA\n\n>Genome2\n\nTTAGGC\n");

        List<FastaRecord> records = Input.readFasta(file.toString());

        assertEquals(2, records.size());
        assertEquals("ATGCATGCTA", records.get(0).getSequence());
        assertEquals("TTAGGC", records.get(1).getSequence());
        assertEquals(10, records.get(0).getLength());
        assertEquals(6, records.get(1).getLength());
    }
}