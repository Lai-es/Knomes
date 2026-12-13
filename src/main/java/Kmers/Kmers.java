package Kmers;

import java.util.ArrayList;
import java.util.List;
import java.util.function.LongConsumer;

public class Kmers {

    public static List<String> generateKmers(String sequence, int k) {

        List<String> kmers = new ArrayList<>();

        for (int i = 0; i <= sequence.length() - k; i++) {

            String kmer = sequence.substring(i, i + k);

            kmers.add(kmer);
        }

        return kmers;
    }

    public static String reverseComplement(String sequence) {

        StringBuilder result = new StringBuilder();

        for (int i = sequence.length() - 1; i >= 0; i--) {

            char base = sequence.charAt(i);

            switch (base) {
                case 'A' -> result.append('T');
                case 'T' -> result.append('A');
                case 'C' -> result.append('G');
                case 'G' -> result.append('C');
                default -> result.append('N');
            }
        }

        return result.toString();
    }

    public static String canonicalKmer(String kmer) {

        String reverse = reverseComplement(kmer);

        if (kmer.compareTo(reverse) <= 0) {
            return kmer;
        } else {
            return reverse;
        }
    }

    public static long encodeKmer(String kmer) {

        if (kmer.isEmpty() || kmer.length() > 32) {
            throw new IllegalArgumentException(
                    "K-mer length must be between 1 and 32");
        }

        long encoded = 0;

        for (int i = 0; i < kmer.length(); i++) {

            char base = Character.toUpperCase(kmer.charAt(i));

            int value;

            switch (base) {
                case 'A' -> value = 0;
                case 'C' -> value = 1;
                case 'G' -> value = 2;
                case 'T' -> value = 3;
                default -> throw new IllegalArgumentException(
                        "Invalid nucleotide: " + base);
            }

            encoded = (encoded << 2) | value;
        }

        return encoded;
    }

    public static List<Long> generateCanonicalKmers(
            String sequence, int k) {

        List<Long> canonicalKmers = new ArrayList<>();

        forEachCanonicalKmer(sequence, k, canonicalKmers::add);

        return canonicalKmers;
    }

    public static void forEachCanonicalKmer(
            String sequence, int k, LongConsumer consumer) {

        if (k < 1 || k > 32) {
            throw new IllegalArgumentException(
                    "k must be between 1 and 32");
        }

        long forward = 0;
        long reverse = 0;

        long mask = (k == 32)
                ? -1L
                : (1L << (2 * k)) - 1;

        int validBases = 0;

        for (int i = 0; i < sequence.length(); i++) {

            char base = Character.toUpperCase(sequence.charAt(i));

            int value;

            switch (base) {
                case 'A' -> value = 0;
                case 'C' -> value = 1;
                case 'G' -> value = 2;
                case 'T' -> value = 3;
                default -> value = -1;
            }

            if (value == -1) {

                forward = 0;
                reverse = 0;
                validBases = 0;

                continue;
            }

            forward = ((forward << 2) | value) & mask;

            reverse = (reverse >>> 2)
                    | ((long) (3 - value) << (2 * (k - 1)));

            if (validBases < k) {
                validBases++;
            }

            if (validBases == k) {

                long canonical;

                if (Long.compareUnsigned(forward, reverse) <= 0) {
                    canonical = forward;
                } else {
                    canonical = reverse;
                }

                consumer.accept(canonical);
            }
        }
    }
}