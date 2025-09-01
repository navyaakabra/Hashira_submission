// File: solve.java
// Requires org.json (e.g., json-20240303.jar)

import java.nio.file.*;
import java.util.*;
import org.json.*;

public class solve {

    // decoding to get the integer
    private static long parseBaseValue(String s, int base) {
        long val = 0;
        for (char ch : s.toCharArray()) {
            int d;
            if (ch >= '0' && ch <= '9') d = ch - '0';
            else if (ch >= 'A' && ch <= 'Z') d = 10 + (ch - 'A');
            else if (ch >= 'a' && ch <= 'z') d = 10 + (ch - 'a');
            else throw new IllegalArgumentException("Bad digit: " + ch);
            if (d >= base) throw new IllegalArgumentException("Digit " + ch + " not valid for base " + base);
            val = val * base + d;
        }
        return val;
    }

    // solving equation
    private static double[] solve3x3(double[][] A, double[] b) {
        // Augment
        double[][] M = new double[3][4];
        for (int i = 0; i < 3; i++) {
            System.arraycopy(A[i], 0, M[i], 0, 3);
            M[i][3] = b[i];
        }

        // Forward elimination with partial pivoting
        for (int col = 0; col < 3; col++) {
            // pivot
            int pivot = col;
            for (int r = col + 1; r < 3; r++)
                if (Math.abs(M[r][col]) > Math.abs(M[pivot][col])) pivot = r;
            double[] tmp = M[col]; M[col] = M[pivot]; M[pivot] = tmp;

            // normalize row
            double div = M[col][col];
            if (Math.abs(div) < 1e-12) throw new RuntimeException("Singular system");
            for (int j = col; j < 4; j++) M[col][j] /= div;

            // eliminate below
            for (int r = col + 1; r < 3; r++) {
                double f = M[r][col];
                for (int j = col; j < 4; j++) M[r][j] -= f * M[col][j];
            }
        }

        // Back substitution
        double[] x = new double[3];
        for (int i = 2; i >= 0; i--) {
            double sum = M[i][3];
            for (int j = i + 1; j < 3; j++) sum -= M[i][j] * x[j];
            x[i] = sum; // row is already normalized
        }
        return x; // [a, b, c]
    }

    public static void main(String[] args) throws Exception {
        // If you want to pass a filename, use args[0]; else default to "TestCase1.json"
        String file = (args.length > 0) ? args[0] : "TestCase1.json";
        String content = Files.readString(Paths.get(file));

        JSONObject obj = new JSONObject(content);
        JSONObject keys = obj.getJSONObject("keys");
        int k = keys.getInt("k"); // for quadratic this will be 3

        // Collect (x, y) pairs: x is the numeric key, y is decoded "value" in given "base"
        List<long[]> points = new ArrayList<>();
        for (String key : obj.keySet()) {
            if (key.equals("keys")) continue;
            int x = Integer.parseInt(key);
            JSONObject e = obj.getJSONObject(key);
            int base = Integer.parseInt(e.getString("base"));
            String valueStr = e.getString("value");
            long y = parseBaseValue(valueStr, base);
            points.add(new long[]{x, y});
        }

        // Sort by x and take the first k points
        points.sort(Comparator.comparingLong(p -> p[0]));
        if (points.size() < k) throw new RuntimeException("Not enough points to solve");
        List<long[]> use = points.subList(0, k);

        // Build A and b for ax^2 + bx + c
        double[][] A = new double[3][3];
        double[] B = new double[3];
        for (int i = 0; i < 3; i++) {
            long xi = use.get(i)[0];
            long yi = use.get(i)[1];
            A[i][0] = (double) xi * xi; // x^2
            A[i][1] = (double) xi;      // x
            A[i][2] = 1.0;              // 1
            B[i] = yi;
        }

        double[] coeff = solve3x3(A, B); // coeff[0]=a, coeff[1]=b, coeff[2]=c
        double c = coeff[2];

        // Print c; if it's (almost) an integer, print as integer
        if (Math.abs(c - Math.rint(c)) < 1e-9) {
            System.out.println((long) Math.rint(c));
        } else {
            System.out.printf(Locale.ROOT, "%.6f%n", c);
        }
    }
}
