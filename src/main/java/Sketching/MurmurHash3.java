package Sketching;

/**
 * MurmurHash3, x64 128-bit variant (Austin Appleby, public domain), of which we keep
 * the first 64 bits. This is exactly what Mash does: it calls MurmurHash3_x64_128 on
 * the canonical k-mer string with seed 42 and keeps the first 64-bit word.
 * <p>
 * Why a hash function at all? We want every k-mer to get a "random-looking" number,
 * so that taking the s smallest numbers is the same as taking a random sample of k-mers
 * (Chapter 14.1.2-14.1.3). Similar k-mers (e.g. differing in one letter) must get
 * completely unrelated hash values; MurmurHash3 mixes the bits thoroughly to achieve that.
 * <p>
 * Java has no unsigned 64-bit type, so a long holds the 64 bits and we compare hash
 * values with Long.compareUnsigned wherever order matters.
 */
public final class MurmurHash3 {
    private static final long C1 = 0x87c37b91114253d5L;
    private static final long C2 = 0x4cf5ad432745937fL;

    private MurmurHash3() {
    }

    /**
     * @param data the bytes to hash (for us: the k-mer letters as ASCII)
     * @param off  first byte
     * @param len  number of bytes
     * @param seed the seed; a different seed gives a different hash function
     * @return the first 64 bits (h1) of MurmurHash3_x64_128
     */
    public static long hash64(byte[] data, int off, int len, int seed) {
        long h1 = seed & 0xffffffffL; // the seed is an unsigned 32-bit value
        long h2 = seed & 0xffffffffL;
        final int nblocks = len / 16;

        // body: process 16 bytes at a time, as two little-endian 64-bit words
        for (int i = 0; i < nblocks; i++) {
            int p = off + 16 * i;
            long k1 = getLongLE(data, p);
            long k2 = getLongLE(data, p + 8);

            k1 *= C1;
            k1 = Long.rotateLeft(k1, 31);
            k1 *= C2;
            h1 ^= k1;
            h1 = Long.rotateLeft(h1, 27);
            h1 += h2;
            h1 = h1 * 5 + 0x52dce729;

            k2 *= C2;
            k2 = Long.rotateLeft(k2, 33);
            k2 *= C1;
            h2 ^= k2;
            h2 = Long.rotateLeft(h2, 31);
            h2 += h1;
            h2 = h2 * 5 + 0x38495ab5;
        }

        // tail: the remaining 0..15 bytes
        long k1 = 0, k2 = 0;
        int tail = off + 16 * nblocks;
        switch (len & 15) {
            case 15: k2 ^= (data[tail + 14] & 0xffL) << 48;
            case 14: k2 ^= (data[tail + 13] & 0xffL) << 40;
            case 13: k2 ^= (data[tail + 12] & 0xffL) << 32;
            case 12: k2 ^= (data[tail + 11] & 0xffL) << 24;
            case 11: k2 ^= (data[tail + 10] & 0xffL) << 16;
            case 10: k2 ^= (data[tail + 9] & 0xffL) << 8;
            case 9:
                k2 ^= (data[tail + 8] & 0xffL);
                k2 *= C2;
                k2 = Long.rotateLeft(k2, 33);
                k2 *= C1;
                h2 ^= k2;
            case 8: k1 ^= (data[tail + 7] & 0xffL) << 56;
            case 7: k1 ^= (data[tail + 6] & 0xffL) << 48;
            case 6: k1 ^= (data[tail + 5] & 0xffL) << 40;
            case 5: k1 ^= (data[tail + 4] & 0xffL) << 32;
            case 4: k1 ^= (data[tail + 3] & 0xffL) << 24;
            case 3: k1 ^= (data[tail + 2] & 0xffL) << 16;
            case 2: k1 ^= (data[tail + 1] & 0xffL) << 8;
            case 1:
                k1 ^= (data[tail] & 0xffL);
                k1 *= C1;
                k1 = Long.rotateLeft(k1, 31);
                k1 *= C2;
                h1 ^= k1;
            default:
        }

        // finalization: mix in the length and scramble the bits once more
        h1 ^= len;
        h2 ^= len;
        h1 += h2;
        h2 += h1;
        h1 = fmix64(h1);
        h2 = fmix64(h2);
        h1 += h2;
        // h2 += h1;  // second half of the 128-bit result, not needed
        return h1;
    }

    /** final bit mixer of MurmurHash3: every input bit affects every output bit */
    static long fmix64(long k) {
        k ^= k >>> 33;
        k *= 0xff51afd7ed558ccdL;
        k ^= k >>> 33;
        k *= 0xc4ceb9fe1a85ec53L;
        k ^= k >>> 33;
        return k;
    }

    private static long getLongLE(byte[] b, int p) {
        return (b[p] & 0xffL) | (b[p + 1] & 0xffL) << 8 | (b[p + 2] & 0xffL) << 16 | (b[p + 3] & 0xffL) << 24
                | (b[p + 4] & 0xffL) << 32 | (b[p + 5] & 0xffL) << 40 | (b[p + 6] & 0xffL) << 48 | (b[p + 7] & 0xffL) << 56;
    }
}