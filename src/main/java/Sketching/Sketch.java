package Sketching;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * The bottom-s sketch S(A) of one genome: the s smallest hash values of its canonical k-mers,
 * stored in ascending unsigned order, together with the parameters it was made with.
 * Two sketches can only be compared if k, s and seed agree.
 * <p>
 * Part 2c: save sketches to disk and load them again, so that a large collection of genomes is
 * sketched once and then compared many times. A sketch with s = 1000 takes about 8 KB.
 * <p>
 * File format (binary, big-endian, via DataOutputStream), one file may hold many sketches:
 * <pre>
 *   magic "KSKETCH1"  (8 bytes)
 *   int   number of sketches
 *   per sketch: UTF name, int k, int s, int seed, int n, then n longs (the hash values)
 * </pre>
 */
public final class Sketch {
    private static final byte[] MAGIC = "KSKETCH1".getBytes();

    private final String name;
    private final int k;
    private final int s;
    private final int seed;
    private final long[] hashes; // ascending, unsigned order; length <= s

    public Sketch(String name, int k, int s, int seed, long[] hashes) {
        this.name = name;
        this.k = k;
        this.s = s;
        this.seed = seed;
        this.hashes = hashes;
        if (hashes.length > s)
            throw new IllegalArgumentException("sketch holds " + hashes.length + " values, more than s=" + s);
        for (int i = 1; i < hashes.length; i++)
            if (Long.compareUnsigned(hashes[i - 1], hashes[i]) >= 0)
                throw new IllegalArgumentException("hash values must be strictly ascending (unsigned)");
    }

    public String getName() {
        return name;
    }

    public int getK() {
        return k;
    }

    public int getS() {
        return s;
    }

    public int getSeed() {
        return seed;
    }

    /** number of hash values; equals s unless the genome has fewer than s distinct k-mers */
    public int size() {
        return hashes.length;
    }

    /** the i-th smallest hash value */
    public long get(int i) {
        return hashes[i];
    }

    public long[] getHashes() {
        return hashes.clone();
    }

    /** true if the two sketches were made with the same k, s and seed */
    public boolean isCompatible(Sketch other) {
        return k == other.k && s == other.s && seed == other.seed;
    }

    @Override
    public boolean equals(Object o) {
        return o instanceof Sketch that && name.equals(that.name) && k == that.k && s == that.s
                && seed == that.seed && Arrays.equals(hashes, that.hashes);
    }

    @Override
    public int hashCode() {
        return name.hashCode() * 31 + Arrays.hashCode(hashes);
    }

    @Override
    public String toString() {
        return "Sketch[" + name + ", k=" + k + ", s=" + s + ", seed=" + seed + ", values=" + hashes.length + "]";
    }

    // ---------------- saving and loading ----------------

    public static void save(List<Sketch> sketches, Path file) throws IOException {
        try (var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file)))) {
            out.write(MAGIC);
            out.writeInt(sketches.size());
            for (var sk : sketches) {
                out.writeUTF(sk.name);
                out.writeInt(sk.k);
                out.writeInt(sk.s);
                out.writeInt(sk.seed);
                out.writeInt(sk.hashes.length);
                for (long h : sk.hashes)
                    out.writeLong(h);
            }
        }
    }

    public static List<Sketch> load(Path file) throws IOException {
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
            var magic = new byte[MAGIC.length];
            in.readFully(magic);
            if (!Arrays.equals(magic, MAGIC))
                throw new IOException("not a sketch file: " + file);
            var count = in.readInt();
            var list = new ArrayList<Sketch>(count);
            for (int i = 0; i < count; i++) {
                var name = in.readUTF();
                var k = in.readInt();
                var s = in.readInt();
                var seed = in.readInt();
                var n = in.readInt();
                var hashes = new long[n];
                for (int j = 0; j < n; j++)
                    hashes[j] = in.readLong();
                list.add(new Sketch(name, k, s, seed, hashes));
            }
            return list;
        }
    }
}