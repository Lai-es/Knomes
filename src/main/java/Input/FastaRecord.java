package Input;

public class FastaRecord {

    private final String name;
    private final String sequence;
    private final int length;

    public FastaRecord(String name, String sequence) {
        this.name = name;
        this.sequence = sequence;
        this.length = sequence.length();
    }
    public String getName() {
        return name;
    }

    public String getSequence() {
        return sequence;
    }

    public int getLength() {
        return length;
    }
}
