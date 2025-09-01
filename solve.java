// File: solve.java
// Compile: javac -cp .:json-20240303.jar solve.java
// Run:     java  -cp .:json-20240303.jar:. solve TestCase1.json

import java.nio.file.*;
import java.util.*;
import java.math.*;
import org.json.*;

public class solve {

    // Parse value written in arbitrary base into BigInteger (supports up to base 36)
    private static BigInteger parseBaseBigInt(String s, int base) {
        BigInteger B = BigInteger.valueOf(base);
        BigInteger val = BigInteger.ZERO;
        for (char ch : s.toCharArray()) {
            int d;
            if (ch >= '0' && ch <= '9') d = ch - '0';
            else if (ch >= 'A' && ch <= 'Z') d = 10 + (ch - 'A');
            else if (ch >= 'a' && ch <= 'z') d = 10 + (ch - 'a');
            else throw new IllegalArgumentException("Bad digit: " + ch);
            if (d >= base) throw new IllegalArgumentException("Digit " + ch + " not valid for base " + base);
            val = val.multiply(B).add(BigInteger.valueOf(d));
        }
        return val;
    }

    // Solve 3x3 linear system A*x=b using BigDecimal Gaussian elimination (partial pivoting)
    private static BigDecimal[] solve3x3(BigDecimal[][] A, BigDecimal[] b) {
        MathContext MC = new MathContext(50, RoundingMode.HALF_UP); // high precision
        BigDecimal[][] M = new BigDecimal[3][4];
        for (int i = 0; i < 3; i++) {
            System.arraycopy(A[i], 0, M[i], 0, 3);
            M[i][3] = b[i];
        }

        for (int col = 0; col < 3; col++) {
            // pivot
            int pivot = col;
            for (int r = col + 1; r < 3; r++) {
                if (M[r][col].abs().compareTo(M[pivot][col].abs()) > 0) pivot = r;
            }
            BigDecimal[] tmp = M[col]; M[col] = M[pivot]; M[pivot] = tmp;

            BigDecimal div = M[col][col];
            if (div.abs().compareTo(new BigDecimal("1e-40")) <= 0)
                throw new RuntimeException("Singular/ill-conditioned system");

            // normalize pivot row
            for (int j = col; j < 4; j++) M[col][j] = M[col][j].divide(div, MC);

            // eliminate below
            for (int r = col + 1; r < 3; r++) {
                BigDecimal f = M[r][col];
                for (int j = col; j < 4; j++) {
                    M[r][j] = M[r][j].subtract(f.multiply(M[col][j], MC), MC);
                }
            }
        }

        // back substitution
        BigDecimal[] x = new BigDecimal[3];
        for (int i = 2; i >= 0; i--) {
            BigDecimal sum = M[i][3];
            for (int j = i + 1; j < 3; j++) sum = sum.subtract(M[i][j].multiply(x[j], MC), MC);
            x[i] = sum; // row already normalized
        }
        return x; // [a, b, c]
    }

    public static void main(String[] args) throws Exception {
        String file = (args.length > 0) ? args[0] : "TestCase1.json";
        String content = Files.readString(Paths.get(file));

        JSONObject obj = new JSONObject(content);
        JSONObject keys = obj.getJSONObject("keys");
        int k = keys.getInt("k");

        // collect (x, y) pairs
        List<long[]> xs = new ArrayList<>();
        List<BigInteger> ys = new ArrayList<>();

        for (String key : obj.keySet()) {
            if (key.equals("keys")) continue;
            int x = Integer.parseInt(key);
            JSONObject e = obj.getJSONObject(key);
            int base = Integer.parseInt(e.getString("base"));
            String valueStr = e.getString("value");
            BigInteger y = parseBaseBigInt(valueStr, base);

            xs.add(new long[]{x});
            ys.add(y);
        }

        // sort by x
        List<Integer> idx = new ArrayList<>();
        for (int i = 0; i < xs.size(); i++) idx.add(i);
        idx.sort(Comparator.comparingLong(i2 -> xs.get(i2)[0]));

        // use the first k points after sorting (or all if fewer provided)
        int m = Math.min(k, idx.size());
        if (m < 3) throw new RuntimeException("Need at least 3 points");

        // Build normal equation sums for quadratic fit:
        // S0=Σ1, S1=Σx, S2=Σx^2, S3=Σx^3, S4=Σx^4
        // T0=Σy, T1=Σx*y, T2=Σx^2*y
        long S0 = 0, S1 = 0, S2 = 0, S3 = 0, S4 = 0;
        BigDecimal T0 = BigDecimal.ZERO, T1 = BigDecimal.ZERO, T2 = BigDecimal.ZERO;
        MathContext MC = new MathContext(50, RoundingMode.HALF_UP);

        for (int t = 0; t < m; t++) {
            int id = idx.get(t);
            long x = xs.get(id)[0];
            BigInteger yBI = ys.get(id);
            BigDecimal y = new BigDecimal(yBI);

            long x2 = x * x;
            long x3 = x2 * x;
            long x4 = x2 * x2;

            S0 += 1;
            S1 += x;
            S2 += x2;
            S3 += x3;
            S4 += x4;

            T0 = T0.add(y, MC);
            T1 = T1.add(y.multiply(BigDecimal.valueOf(x), MC), MC);
            T2 = T2.add(y.multiply(BigDecimal.valueOf(x2), MC), MC);
        }

        // A * [a b c]^T = B  (normal equations)
        BigDecimal[][] A = new BigDecimal[][] {
            { BigDecimal.valueOf(S4), BigDecimal.valueOf(S3), BigDecimal.valueOf(S2) },
            { BigDecimal.valueOf(S3), BigDecimal.valueOf(S2), BigDecimal.valueOf(S1) },
            { BigDecimal.valueOf(S2), BigDecimal.valueOf(S1), BigDecimal.valueOf(S0) }
        };
        BigDecimal[] B = new BigDecimal[] { T2, T1, T0 };

        BigDecimal[] coeff = solve3x3(A, B); // coeff[0]=a, [1]=b, [2]=c
        BigDecimal c = coeff[2];

        // Print c (as integer if effectively integral)
        BigDecimal rounded = c.setScale(0, RoundingMode.HALF_UP);
        if (c.subtract(rounded, MC).abs().compareTo(new BigDecimal("1e-9")) < 0) {
            System.out.println(rounded.toPlainString());
        } else {
            // 12 significant digits is usually enough; adjust if you want more
            System.out.println(c.round(new MathContext(12, RoundingMode.HALF_UP)).toPlainString());
        }
    }
}
