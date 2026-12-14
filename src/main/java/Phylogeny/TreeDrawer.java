package Phylogeny;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Draws a horizontally centered ASCII-tree for up to 24 taxa
 * @author Anthropic Claude Sonnet 5.5
 */
public class TreeDrawer {

    //standard terminal dimensions: 80x24 chars
    private static final int WIDTH = 80;
    private static final int HEIGHT = 24;
    private static final int MAX_STEP = 8; // max columns per tree level

    private static char[][] grid;
    private static int rowStep;   // rows between consecutive leaves (2 = blank row between)
    private static int colStep;   // columns per depth level
    private static int nextLeaf;  // index of the next leaf to place
    private static int maxCol;    // rightmost column that was drawn on
    private static int leafCol;   // column where every leaf's line ends; labels start one column after it

    /** Draws the tree below {@code root} as a centered ASCII-tree and saves it as a string */
    public static String draw(Node root) {
        // Pass 1: leaves, max depth, longest leaf label
        int[] stats = new int[3];
        collectStats(root, null, 0, stats);
        int leaves = stats[0], maxDepth = stats[1], maxLabel = stats[2];

        if (leaves > HEIGHT || leaves <= 1) {//too many or not enough taxa to draw, dont do it
            return "";
        }

        rowStep = (2 * leaves - 1 <= HEIGHT) ? 2 : 1;
        colStep = (maxDepth == 0) ? 1 : Math.clamp((WIDTH - 1 - maxLabel) / maxDepth, 1, MAX_STEP);
        leafCol = maxDepth * colStep;

        int contentHeight = (leaves - 1) * rowStep + 1;
        grid = new char[contentHeight][WIDTH];
        for (char[] row : grid) Arrays.fill(row, ' ');

        // Pass 2: draw
        nextLeaf = 0;
        maxCol = 0;
        place(root, null, 0);

        // Horizontal centering only; no vertical padding
        int leftPad = (WIDTH - (maxCol + 1)) / 2;

        StringBuilder sb = new StringBuilder();
        for (int g = 0; g < grid.length; g++) {
            String line = " ".repeat(leftPad) + new String(grid[g]);
            sb.append(line.stripTrailing());
            if (g < grid.length - 1) sb.append('\n');
        }
        return sb.toString();
    }

    /** Draws the subtree and returns the row where this node attaches. */
    private static int place(Node node, Node parent, int depth) {
        int col = depth * colStep;
        List<Node> kids = children(node, parent);

        if (kids.isEmpty()) {
            int row = nextLeaf++ * rowStep;
            String label = labelOf(node);
            int avail = Math.max(0, WIDTH - (leafCol + 1));
            if (label.length() > avail) label = label.substring(0, avail);
            for (int i = 0; i < label.length(); i++) {
                put(row, leafCol + 1 + i, label.charAt(i));
            }
            return row;
        }

        int[] rows = new int[kids.size()];
        boolean[] kidIsLeaf = new boolean[kids.size()];
        for (int i = 0; i < kids.size(); i++) {
            Node kid = kids.get(i);
            kidIsLeaf[i] = children(kid, node).isEmpty();
            rows[i] = place(kid, node, depth + 1);
        }

        // Horizontal lines first: leaves run out to leafCol, internal nodes to the next level
        int internalChildCol = col + colStep;
        for (int i = 0; i < rows.length; i++) {
            int end = kidIsLeaf[i] ? leafCol : internalChildCol;
            for (int c = col; c < end; c++) put(rows[i], c, '_');
        }
        // ... then the vertical bar, which overwrites '_' at the corner
        int first = rows[0], last = rows[rows.length - 1];
        for (int r = first + 1; r <= last; r++) put(r, col, '|');

        return (first + last) / 2;
    }

    private static void put(int row, int col, char ch) {
        if (row < 0 || row >= grid.length || col < 0 || col >= WIDTH) return;
        grid[row][col] = ch;
        if (ch != ' ') maxCol = Math.max(maxCol, col);
    }

    private static void collectStats(Node node, Node parent, int depth, int[] s) {
        s[1] = Math.max(s[1], depth);
        List<Node> kids = children(node, parent);
        if (kids.isEmpty()) {
            s[0]++;
            s[2] = Math.max(s[2], labelOf(node).length());
            return;
        }
        for (Node k : kids) collectStats(k, node, depth + 1, s);
    }

    /** Neighbors except the one we came from (the edges are undirected). */
    private static List<Node> children(Node node, Node parent) {
        List<Node> result = new ArrayList<>();
        for (Node.Edge e : node.getEdges()) {
            if (e.getTarget() != parent) result.add(e.getTarget());
        }
        return result;
    }

    private static String labelOf(Node node) {
        return node.getLabel() == null ? "" : node.getLabel();
    }
}
