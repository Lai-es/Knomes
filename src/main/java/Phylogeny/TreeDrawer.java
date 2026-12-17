package Phylogeny;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Draws a horizontally centered tree for up to 24 taxa
 * @author Anthropic Claude Sonnet 5.5
 */
public class TreeDrawer {

    //standard terminal dimensions: 80x24 chars
    private static final int WIDTH = 80;
    private static final int HEIGHT = 24;
    private static final int MAX_STEP = 8; // max columns per tree level

    // Connection flags of a grid cell
    private static final int UP = 1, DOWN = 2, LEFT = 4, RIGHT = 8;

    // Indexed by the UP|DOWN|LEFT|RIGHT bitmask
    private static final char[] GLYPHS = {
            ' ', '│', '│', '│',   //  0-3 : none, up, down, up+down
            '─', '┘', '┐', '┤',   //  4-7 : left, up+left, down+left, up+down+left
            '─', '└', '┌', '├',   //  8-11: right, up+right, down+right, up+down+right
            '─', '┴', '┬', '┼'    // 12-15: left+right, up+left+right, down+left+right, all
    };

    private static int[][] links;    // connection flags per cell
    private static char[][] labels;  // leaf label characters per cell
    private static int colStep;      // columns per depth level
    private static int leafCol;      // column where every leaf's line ends; labels start one column after it
    private static int nextLeaf;     // index of the next leaf to place
    private static int maxCol;       // rightmost column that was drawn on

    /** Draws the tree below {@code root} as a centered tree and returns it as a string */
    public static String draw(Node root) {
        // Pass 1: leaves, max depth, longest leaf label
        int[] stats = new int[3];
        collectStats(root, null, 0, stats);
        int leaves = stats[0], maxDepth = stats[1], maxLabel = stats[2];

        if (leaves > HEIGHT || leaves <= 1) {
            return "Tree has " + leaves + " leaves, but only " + HEIGHT + " rows are available for drawing";
        }

        colStep = (maxDepth == 0) ? 1 : Math.clamp((WIDTH - 1 - maxLabel) / maxDepth, 1, MAX_STEP);
        leafCol = maxDepth * colStep;

        links = new int[leaves][WIDTH];
        labels = new char[leaves][WIDTH];
        for (char[] row : labels) Arrays.fill(row, ' ');

        // Pass 2: draw
        nextLeaf = 0;
        maxCol = 0;
        place(root, null, 0);

        // Horizontal centering only
        int leftPad = (WIDTH - (maxCol + 1)) / 2;

        StringBuilder sb = new StringBuilder();
        sb.append("Phylogenetic tree on the ").append(leaves).append(" input sequences:\n\n");
        for (int r = 0; r < leaves; r++) {
            StringBuilder line = new StringBuilder(" ".repeat(leftPad));
            for (int c = 0; c < WIDTH; c++) {
                line.append(labels[r][c] != ' ' ? labels[r][c] : GLYPHS[links[r][c]]);
            }
            sb.append(line.toString().stripTrailing());
            if (r < leaves - 1) sb.append('\n');
        }
        return sb.toString();
    }

    /** Draws the subtree and returns the row where this node attaches. */
    private static int place(Node node, Node parent, int depth) {
        int col = depth * colStep;
        List<Node> kids = children(node, parent);

        if (kids.isEmpty()) {
            int row = nextLeaf++;
            String label = labelOf(node);
            int start = leafCol + 1;
            int avail = Math.max(0, WIDTH - start);
            if (label.length() > avail) label = label.substring(0, avail);
            for (int i = 0; i < label.length(); i++) {
                putLabel(row, start + i, label.charAt(i));
            }
            return row;
        }

        int[] rows = new int[kids.size()];
        for (int i = 0; i < kids.size(); i++) {
            rows[i] = place(kids.get(i), node, depth + 1);
        }

        // Vertical bar at this node's column, from the first to the last child row
        int first = rows[0], last = rows[rows.length - 1];
        for (int r = first; r <= last; r++) {
            int bits = 0;
            if (r > first) bits |= UP;
            if (r < last) bits |= DOWN;
            link(r, col, bits);
        }

        // Branch to each child, on the child's own row
        for (int i = 0; i < kids.size(); i++) {
            boolean kidIsLeaf = children(kids.get(i), node).isEmpty();
            int stop = kidIsLeaf ? leafCol : col + colStep; // exclusive end of the line
            link(rows[i], col, RIGHT);
            for (int c = col + 1; c < stop; c++) link(rows[i], c, LEFT | RIGHT);
            if (!kidIsLeaf) link(rows[i], stop, LEFT); // joins the child's own vertical bar
        }

        return (first + last) / 2;
    }

    /** Adds connection flags to a cell (OR, so draw order doesn't matter). */
    private static void link(int row, int col, int bits) {
        if (bits == 0 || row < 0 || row >= links.length || col < 0 || col >= WIDTH) return;
        links[row][col] |= bits;
        maxCol = Math.max(maxCol, col);
    }

    private static void putLabel(int row, int col, char ch) {
        if (row < 0 || row >= labels.length || col < 0 || col >= WIDTH) return;
        labels[row][col] = ch;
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

    /** Neighbours except the one we came from (the edges are undirected). */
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