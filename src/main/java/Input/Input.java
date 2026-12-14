package Input;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;

public class Input {

    public static List<FastaRecord> readFasta(String filePath) throws IOException {

        List<FastaRecord> records = new ArrayList<>();

        try (InputStream fileStream = new FileInputStream(filePath);
             InputStream inputStream = filePath.endsWith(".gz")
                     ? new GZIPInputStream(fileStream)
                     : fileStream;
             BufferedReader reader = new BufferedReader(new InputStreamReader(inputStream))) {

            String line;
            String name = null;
            StringBuilder sequence = new StringBuilder();

            while ((line = reader.readLine()) != null) {

                line = line.trim();

                if (line.isEmpty()) {
                    continue;
                }

                if (line.startsWith(">")) {

                    if (name != null) {
                        records.add(new FastaRecord(name, sequence.toString()));
                    }

                    name = line.substring(1).trim();

                    if (name.isEmpty()) {
                        throw new IOException("Empty FASTA header");
                    }

                    sequence = new StringBuilder();

                } else {

                    if (name == null) {
                        throw new IOException("Sequence found before FASTA header");
                    }

                    sequence.append(line);
                }
            }

            if (name != null) {
                records.add(new FastaRecord(name, sequence.toString()));
            }
        }

        return records;
    }
}