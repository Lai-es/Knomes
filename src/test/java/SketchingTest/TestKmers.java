package SketchingTest;

import Kmers.Kmers;
import Sketching.*;

import java.util.Random;
import java.util.function.LongConsumer;

/**
 * Test helpers: k-mers and sketches of test sequences (k-mers come from Part 1, Kmers),
 * random DNA, mutated copies and reverse complements.
 */
public final class TestKmers {
    private TestKmers() {
    }

    /** canonical k-mers from Part 1 */
    public static void forEachCanonical(String seq, int k, LongConsumer action) {
        Kmers.forEachCanonicalKmer(seq, k, action);
    }

    public static Sketch sketch(String name, String seq, int k, int s) {
        return SketchBuilder.fromSequence(name, seq, k, s);
    }

    public static String randomDna(int length, long seed) {
        var random = new Random(seed);
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++)
            sb.append("ACGT".charAt(random.nextInt(4)));
        return sb.toString();
    }

    /** substitute each position with probability rate by one of the three other letters */
    public static String mutate(String seq, double rate, long seed) {
        var random = new Random(seed);
        var sb = new StringBuilder(seq);
        for (int i = 0; i < sb.length(); i++) {
            if (random.nextDouble() < rate) {
                var old = sb.charAt(i);
                char c;
                do {
                    c = "ACGT".charAt(random.nextInt(4));
                } while (c == old);
                sb.setCharAt(i, c);
            }
        }
        return sb.toString();
    }

    public static String reverseComplement(String seq) {
        var sb = new StringBuilder(seq.length());
        for (int i = seq.length() - 1; i >= 0; i--)
            sb.append(switch (seq.charAt(i)) {
                case 'A' -> 'T';
                case 'C' -> 'G';
                case 'G' -> 'C';
                case 'T' -> 'A';
                default -> 'N';
            });
        return sb.toString();
    }
}