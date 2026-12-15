% Reproduce every number in chapter 39 of Error Correction Coding,
% "Finite-Field Fourier Transform", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch39_finite_field_fourier_transform.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch39_finite_field_fourier_transform.py and prints the same lines,
% which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. An element of GF(2^m) is a whole number below 2^m whose bit i is
% the coefficient of x^i, printed highest bit first, and it is printed as a^k
% for alpha^k, or as 0. A word or a spectrum is a row, position 0 first, and a
% batch of words is a matrix with one word to a row.
%
% Several results take a different road from the Python route, so that the two
% routes check each other rather than repeat each other. Products in GF(8),
% GF(16) and GF(64) come from tables of logarithms and antilogarithms rather
% than from shift and XOR. The transform over GF(2^m) is computed as the
% evaluation V_j = v(alpha^j) by Horner's rule, where the Python route sums
% v_i alpha^(ij) term by term, and the evaluation check below runs the other
% way round. The transform over GF(5) and GF(7) is a matrix product, and
% cyclic convolution is a product with a circulant matrix. The linear
% complexity of a periodic spectrum comes from the formula
% L = n - deg gcd(x^n - 1, S(x)), where the Python route runs
% Berlekamp-Massey or a search; Berlekamp-Massey is used here only to print
% the recursion itself. Codewords of the BCH code come from convolving
% message bits with the generator. A table indexed by a field element is
% stored one place to the right, because Octave counts from 1.

1;


% Helpers ----------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', v);
end

function s = jn (v)
  % Whole numbers joined by single spaces.
  if (isempty (v))
    s = '';
  else
    s = strjoin (arrayfun (@(x) sprintf ('%d', x), v(:)', 'UniformOutput', false), ' ');
  end
end

function same (label, c, s)
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function sn (label, c, s)
  same (label, num (c), num (s));
end

function require (label, condition)
  if (condition)
    verdict = 'holds';
  else
    verdict = 'FAILS';
  end
  printf ('  %-62s %s\n', label, verdict);
  if (~condition)
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

function s = rows_joined (M)
  % The rows of a matrix of whole numbers, joined by ' | '.
  parts = cell (1, rows (M));
  for k = 1:rows (M)
    parts{k} = jn (M(k, :));
  end
  s = strjoin (parts, ' | ');
end

function [a, b] = expand2 (a, b)
  if (isscalar (a) && ~isscalar (b))
    a = a * ones (size (b));
  end
  if (isscalar (b) && ~isscalar (a))
    b = b * ones (size (a));
  end
end


% GF(2^m) by logarithm tables --------------------------------------------------
% The field is named by its polynomial: 11 is x^3 + x + 1 for GF(8), 19 is
% x^4 + x + 1 for GF(16) and 67 is x^6 + x + 1 for GF(64).

function [E, L] = build_tables (p)
  q = 2 ^ floor (log2 (p));
  E = zeros (1, q - 1);
  L = -ones (1, q);
  x = 1;
  for k = 0:q-2
    E(k + 1) = x;
    L(x + 1) = k;
    x = x * 2;
    if (x >= q)
      x = bitxor (x, p);
    end
  end
end

function [E, L, n] = tables (p)
  persistent E8 L8 E16 L16 E64 L64
  if (isempty (E16))
    [E8, L8] = build_tables (11);
    [E16, L16] = build_tables (19);
    [E64, L64] = build_tables (67);
  end
  if (p == 11)
    E = E8; L = L8;
  elseif (p == 19)
    E = E16; L = L16;
  else
    E = E64; L = L64;
  end
  n = numel (E);
end

function r = gmul (a, b, p)
  [E, L, n] = tables (p);
  [a, b] = expand2 (a, b);
  r = zeros (size (a));
  m = a > 0 & b > 0;
  r(m) = E(mod (L(a(m) + 1) + L(b(m) + 1), n) + 1);
end

function r = apow (k, p)
  % alpha^k for each entry of k.
  [E, ~, n] = tables (p);
  r = E(mod (k, n) + 1);
end

function r = ginv (a, p)
  [E, L, n] = tables (p);
  r = E(mod (-L(a + 1), n) + 1);
end

function k = glog (a, p)
  [~, L] = tables (p);
  k = L(a + 1);
end

function s = enames (v, p)
  parts = cell (1, numel (v));
  for k = 1:numel (v)
    if (v(k) == 0)
      parts{k} = '0';
    else
      parts{k} = sprintf ('a^%d', glog (v(k), p));
    end
  end
  s = strjoin (parts, ' ');
end

function r = xorsum (v)
  r = 0;
  for k = 1:numel (v)
    r = bitxor (r, v(k));
  end
end

function d = gorder (a, p)
  % Order of a nonzero element: n / gcd(log a, n).
  [~, ~, n] = tables (p);
  d = n / gcd (glog (a, p), n);
end


% The transform over GF(2^m), as evaluation by Horner's rule ------------------

function r = horner_rows (W, x, p)
  % Each row of W, read as a polynomial with constant term first, at x.
  r = zeros (rows (W), 1);
  for i = columns (W):-1:1
    r = bitxor (gmul (r, x, p), W(:, i));
  end
end

function V = dft2 (W, p)
  % One transform per row of W, of length n = 2^m - 1, with omega = alpha.
  n = columns (W);
  V = zeros (rows (W), n);
  for j = 0:n-1
    V(:, j + 1) = horner_rows (W, apow (j, p), p);
  end
end

function v = idft2 (V, p)
  % n is odd, so 1/n is 1 and v_i = V(alpha^-i).
  n = columns (V);
  v = zeros (rows (V), n);
  for i = 0:n-1
    v(:, i + 1) = horner_rows (V, apow (-i, p), p);
  end
end

function V = dft2_sum (v, p)
  % The defining sum, term by term, for one word.
  n = numel (v);
  V = zeros (1, n);
  for j = 0:n-1
    V(j + 1) = xorsum (gmul (v, apow ((0:n-1) * j, p), p));
  end
end


% The transform over a prime field, as a matrix product -------------------------

function r = powmodp (a, e, q)
  r = 1;
  a = mod (a, q);
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mod (r * a, q);
    end
    a = mod (a * a, q);
    e = floor (e / 2);
  end
end

function M = fourier_matrix (w, n, q)
  % M(j+1, i+1) = w^(ij) mod q, built row by row by multiplication.
  M = ones (n, n);
  for j = 1:n-1
    wj = powmodp (w, j, q);
    for i = 1:n-1
      M(j + 1, i + 1) = mod (M(j + 1, i) * wj, q);
    end
  end
end

function V = dftp (W, w, q)
  M = fourier_matrix (w, columns (W), q);
  V = mod (W * M.', q);
end

function v = idftp (V, w, q)
  n = columns (V);
  M = fourier_matrix (powmodp (w, q - 2, q), n, q);
  v = mod (powmodp (n, q - 2, q) * (V * M.'), q);
end

function c = cyclic_conv (f, g, q)
  % c_i = sum_k f_k g_(i-k), as f times a circulant matrix built from g.
  n = numel (f);
  [I, K] = ndgrid (0:n-1, 0:n-1);
  G = g(mod (I - K, n) + 1);
  c = mod ((G * f(:)).', q);
end


% Polynomials over a field, constant term first --------------------------------

function d = pdeg (a)
  k = find (a, 1, 'last');
  if (isempty (k))
    d = -1;
  else
    d = k - 1;
  end
end

function a = pmod2m (a, b, p)
  db = pdeg (b);
  li = ginv (b(db + 1), p);
  da = pdeg (a);
  while (da >= db)
    c = gmul (a(da + 1), li, p);
    sh = da - db;
    a(sh + 1:sh + db + 1) = bitxor (a(sh + 1:sh + db + 1), gmul (c, b(1:db + 1), p));
    da = pdeg (a);
  end
end

function a = pmodp (a, b, q)
  db = pdeg (b);
  li = powmodp (b(db + 1), q - 2, q);
  da = pdeg (a);
  while (da >= db)
    c = mod (a(da + 1) * li, q);
    sh = da - db;
    a(sh + 1:sh + db + 1) = mod (a(sh + 1:sh + db + 1) - c * b(1:db + 1), q);
    da = pdeg (a);
  end
end

function L = lc_gcd (S, p, q)
  % Linear complexity of the periodic sequence S of period n:
  % L = n - deg gcd(x^n - 1, S(x)). With q = 2 the field is GF(2^m) named by
  % p; otherwise it is the prime field GF(q).
  n = numel (S);
  if (q == 2)
    a = [1, zeros(1, n - 1), 1];
  else
    a = [q - 1, zeros(1, n - 1), 1];
  end
  b = S;
  while (pdeg (b) >= 0)
    if (q == 2)
      r = pmod2m (a, b, p);
    else
      r = pmodp (a, b, q);
    end
    a = b;
    b = r;
  end
  L = n - pdeg (a);
end

function [L, C] = bm2 (s, p)
  % Berlekamp-Massey over GF(2^m): the shortest recursion that generates s.
  N = numel (s);
  C = zeros (1, N + 1); C(1) = 1;
  B = zeros (1, N + 1); B(1) = 1;
  L = 0; m = 1; b = 1;
  for k = 0:N-1
    d = s(k + 1);
    for i = 1:L
      d = bitxor (d, gmul (C(i + 1), s(k - i + 1), p));
    end
    if (d == 0)
      m = m + 1;
    else
      coef = gmul (d, ginv (b, p), p);
      T = C;
      C = bitxor (C, [zeros(1, m), gmul(coef, B(1:N + 1 - m), p)]);
      if (2 * L <= k)
        L = k + 1 - L; B = T; b = d; m = 1;
      else
        m = m + 1;
      end
    end
  end
  C = C(1:L + 1);
end

function E = extend (S, lam)
  % E_1..E_15 from E_1..E_4 by E_j = sum_k lam_k E_(j-k), in GF(16).
  E = zeros (1, 15);
  E(1:4) = S;
  for j = 5:15
    t = 0;
    for k = 1:numel (lam) - 1
      t = bitxor (t, gmul (lam(k + 1), E(j - k), 19));
    end
    E(j) = t;
  end
end


% The objects the chapter keeps returning to -----------------------------------

function v = word_at (pos, n)
  v = zeros (1, n);
  v(pos + 1) = 1;
end

function v = poly_word (f, n)
  v = bitand (floor (f ./ 2 .^ (0:n-1)), 1);
end

function W = low_weight_words (n, wmax)
  W = zeros (0, n);
  for w = 0:wmax
    if (w == 0)
      W = [W; zeros(1, n)];
    else
      P = nchoosek (0:n-1, w);
      for k = 1:rows (P)
        W = [W; word_at(P(k, :), n)];
      end
    end
  end
end

function cs = cosets (q, n)
  cs = {};
  seen = false (1, n);
  for s = 0:n-1
    if (seen(s + 1))
      continue;
    end
    c = [];
    j = s;
    while (~any (c == j))
      c(end + 1) = j;
      j = mod (j * q, n);
    end
    seen(c + 1) = true;
    cs{end + 1} = c;
  end
end

function s = cosets_joined (cs)
  parts = cellfun (@jn, cs, 'UniformOutput', false);
  s = strjoin (parts, ' | ');
end

function g = gbch ()
  g = poly_word (bin2dec ('111010001'), 15);
end

function [X, W, Y, V] = good_thomas (v)
  % Length 15 as 3 by 5: length-5 transforms along the rows with alpha^3,
  % then length-3 transforms down the columns with alpha^5.
  X = zeros (3, 5);
  for i1 = 0:2
    for i2 = 0:4
      X(i1 + 1, i2 + 1) = v(mod (5 * i1 + 3 * i2, 15) + 1);
    end
  end
  W = zeros (3, 5);
  for j2 = 0:4
    W(:, j2 + 1) = horner_rows (X, apow (3 * j2, 19), 19);
  end
  Y = zeros (3, 5);
  for j1 = 0:2
    Y(j1 + 1, :) = horner_rows (W.', apow (5 * j1, 19), 19).';
  end
  V = zeros (1, 15);
  for j1 = 0:2
    for j2 = 0:4
      V(mod (10 * j1 + 6 * j2, 15) + 1) = Y(j1 + 1, j2 + 1);
    end
  end
end

function W = test_words ()
  % The 240 distinct words over GF(16) that the Python route uses, one to a row.
  W = zeros (240, 15);
  k = 0;
  for a = 0:14
    for b = 0:15
      k = k + 1;
      W(k, :) = mod (a * 7 + (0:14) * b, 16);
    end
  end
end

function W = gf5_words ()
  % All 625 words of length 4 over GF(5), last position fastest.
  idx = (0:624)';
  W = [floor(idx / 125), mod(floor(idx / 25), 5), mod(floor(idx / 5), 5), mod(idx, 5)];
end


% The checks, in the order of the chapter ------------------------------------

function check_opening ()
  section ('A transform small enough to check by hand: GF(5), n = 4, omega = 2');
  same ('powers of 2 modulo 5', jn (arrayfun (@(k) powmodp (2, k, 5), 0:4)), '1 2 4 3 1');
  M = fourier_matrix (2, 4, 5);
  same ('matrix rows 2^(ij) mod 5', rows_joined (M), '1 1 1 1 | 1 2 4 3 | 1 4 1 4 | 1 3 4 2');
  v = [1 3 0 2];
  t = v .* M(2, :);
  same ('V_1 term by term, then the sum', jn ([t, sum(t)]), '1 6 0 6 13');
  V = dftp (v, 2, 5);
  same ('V = transform of (1, 3, 0, 2)', jn (V), '1 3 1 4');
  sn ('1/4 in GF(5)', powmodp (4, 3, 5), 4);
  same ('2^-1, 2^-2, 2^-3 in GF(5)', jn (arrayfun (@(k) powmodp (3, k, 5), 1:3)), '3 4 2');
  s = sum (V .* arrayfun (@(j) powmodp (3, j, 5), 0:3));
  same ('sum of V_j 2^-j, then 4 times it, then mod 5', jn ([s, 4 * s, mod(4 * s, 5)]), '22 88 3');
  same ('inverse transform of V', jn (idftp (V, 2, 5)), '1 3 0 2');
  W = gf5_words ();
  require ('inverse undoes forward on all 625 words over GF(5)', isequal (idftp (dftp (W, 2, 5), 2, 5), W));
  ev = @(x) sum (v .* x .^ (0:3));
  same ('v(1), v(4), v(3) before reduction', jn ([ev(1), ev(4), ev(3)]), '6 141 64');
  same ('the same modulo 5', jn (mod ([ev(1), ev(4), ev(3)], 5)), '1 1 4');
  require ('they are V_0, V_2, V_3', isequal (mod ([ev(1), ev(4), ev(3)], 5), V([1 3 4])));
  same ('v(4) reduced as it goes: 3 4, 4^3, 2 4^3, the sum', jn (mod ([3 * 4, 4 ^ 3, 2 * 4, 1 + 2 + 0 + 3], 5)), '2 4 3 1');
  ords = arrayfun (@(a) find (arrayfun (@(k) powmodp (a, k, 5), 1:4) == 1, 1), 1:4);
  same ('orders of 1, 2, 3, 4 modulo 5', jn (ords), '1 4 4 2');
  same ('length 2, omega = 4: transform of (1, 3)', jn (dftp ([1 3], 4, 5)), '4 3');
  same ('inverse: sum, difference, 1/2, then the pair', jn ([4 + 3, 4 - 3, powmodp(2, 3, 5), idftp([4 3], 4, 5)]), '7 1 3 1 3');
end

function check_definition ()
  section ('The definition and the inverse');
  M = fourier_matrix (2, 4, 5);
  same ('sum of 2^(ik), i = 0..3, k = 0..3, in GF(5)', jn (mod (sum (M, 2).', 5)), '4 0 0 0');
  sums = arrayfun (@(k) xorsum (apow ((0:14) * k, 19)), 0:14);
  same ('sum of alpha^(ik) over i, GF(16), k = 0..14', jn (sums), '1 0 0 0 0 0 0 0 0 0 0 0 0 0 0');
  d = 1:15;
  same ('lengths n over GF(16): divisors of 15', jn (d(mod (15, d) == 0)), '1 3 5 15');
  d = 1:7;
  same ('lengths n over GF(8): divisors of 7', jn (d(mod (7, d) == 0)), '1 7');
  m = 1;
  while (mod (2 ^ m - 1, 7) ~= 0)
    m = m + 1;
  end
  sn ('smallest m with 7 | 2^m - 1', m, 3);
  sn ('15 times 1 in characteristic 2', mod (15, 2), 1);
  W = test_words ();
  require ('inverse undoes forward on 240 distinct words over GF(16)', isequal (idft2 (dft2 (W, 19), 19), W));
end

function check_evaluation ()
  section ('The transform as evaluation: the locator of chapter 38');
  lam = [1, apow(12, 19), apow(13, 19), zeros(1, 12)];
  fwd = dft2 (lam, 19);
  inv = idft2 (lam, 19);
  same ('Lambda(alpha^j), j = 0..14', enames (fwd, 19), 'a^4 a^13 a^6 a^4 a^12 0 a^11 a^13 a^11 a^12 a^1 a^1 0 a^6 a^0');
  same ('zeros of the forward transform', jn (find (fwd == 0) - 1), '5 12');
  same ('lambda_i = Lambda(alpha^-i), i = 0..14', enames (inv, 19), 'a^4 a^0 a^6 0 a^1 a^1 a^12 a^11 a^13 a^11 0 a^12 a^4 a^6 a^13');
  same ('zeros of the inverse transform', jn (find (inv == 0) - 1), '3 10');
  x = bitxor (bitxor (1, apow (12, 19)), apow (13, 19));
  same ('Lambda(1) = 1 + alpha^12 + alpha^13', [dec2bin(x, 4), ' ', enames(x, 19)], '0011 a^4');
  same ('-5 and -12 modulo 15', jn ([mod(-5, 15), mod(-12, 15)]), '10 3');
  require ('V_j = v(alpha^j) for the locator, every j', isequal (fwd, dft2_sum (lam, 19)));
end

function check_convolution ()
  section ('The convolution theorem over GF(5)');
  f = [1 2 0 0];
  g = [0 0 1 3];
  c = cyclic_conv (f, g, 5);
  same ('c = f cyclically convolved with g', jn (c), '1 0 1 0');
  same ('c_0, c_1, c_2, c_3 term by term', jn ([f(2) * g(4), 0, f(1) * g(3), f(1) * g(4) + f(2) * g(3)]), '6 0 1 5');
  F = dftp (f, 2, 5);
  G = dftp (g, 2, 5);
  same ('F', jn (F), '3 0 4 2');
  same ('G', jn (G), '4 3 3 0');
  same ('F_j G_j', jn (mod (F .* G, 5)), '2 0 2 0');
  same ('C, transformed directly', jn (dftp (c, 2, 5)), '2 0 2 0');
  same ('C_1 and C_2 term by term: 1 + 4 and 1 + 16', jn ([mod(1 + 4, 5), mod(1 + 16, 5)]), '0 2');
  W = gf5_words ();
  FW = dftp (W, 2, 5);
  ok1 = true;
  ok2 = true;
  for k = 1:7:625
    x = W(k, :);
    X = FW(k, :);
    C = zeros (625, 4);
    P = zeros (625, 4);
    for r = 1:625
      C(r, :) = cyclic_conv (x, W(r, :), 5);
      P(r, :) = mod (4 * cyclic_conv (X, FW(r, :), 5), 5);
    end
    ok1 = ok1 && isequal (dftp (C, 2, 5), mod (X .* FW, 5));
    ok2 = ok2 && isequal (dftp (mod (x .* W, 5), 2, 5), P);
  end
  require ('C = F G for 90 x 625 pairs of words over GF(5)', ok1);
  require ('product in time is (1/n) times convolution in frequency', ok2);
end

function check_conjugacy ()
  section ('Conjugacy constraints');
  cs = cosets (2, 15);
  same ('cyclotomic cosets of 2 modulo 15', cosets_joined (cs), '0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11');
  sizes = cellfun (@numel, cs);
  same ('bits per coset: 1 + 4 + 4 + 2 + 4', jn ([sizes, sum(sizes)]), '1 4 4 2 4 15');
  v = 0:15;
  sq = gmul (v, v, 19);
  gf4 = v(gmul (sq, sq, 19) == v);
  keys = arrayfun (@(x) ifelse_log (x), gf4);
  [~, order] = sort (keys);
  same ('solutions of x^4 = x in GF(16)', enames (gf4(order), 19), '0 a^0 a^5 a^10');
  W = low_weight_words (15, 3);
  V = dft2 (W, 19);
  ok = true;
  for j = 0:14
    ok = ok && isequal (V(:, mod (2 * j, 15) + 1), gmul (V(:, j + 1), V(:, j + 1), 19));
  end
  require (sprintf ('V_2j = V_j^2 for all %d binary words of weight up to 3', rows (W)), ok);
  require ('V_0 lies in GF(2) and V_5 in GF(4) for all of them', all (V(:, 1) <= 1) && all (ismember (V(:, 6), gf4)));
  v = word_at ([3 10], 15);
  V1 = dft2 (v, 19)(2);
  same ('V_1 of the word with ones at 3 and 10: alpha^3 + alpha^10', ...
        [dec2bin(apow(3, 19), 4), ' ', dec2bin(apow(10, 19), 4), ' ', ...
         dec2bin(bitxor(apow(3, 19), apow(10, 19)), 4), ' ', enames(V1, 19)], '1000 0111 1111 a^12');
end

function k = ifelse_log (x)
  if (x == 0)
    k = -1;
  else
    k = glog (x, 19);
  end
end

function check_blahut ()
  section ('Linear complexity and Blahut''s theorem');
  E = dft2 (word_at ([3 10], 15), 19);
  same ('E for ones at 3 and 10, j = 0..14', enames (E, 19), '0 a^12 a^9 a^7 a^3 a^10 a^14 a^7 a^6 a^11 a^5 a^11 a^13 a^13 a^14');
  [~, C] = bm2 ([E, E], 19);
  same ('shortest recursion: length, then Lambda', [num(lc_gcd (E, 19, 2)), ' ', enames(C, 19)], '2 a^0 a^12 a^13');
  t1 = gmul (apow (12, 19), E(3), 19);
  t2 = gmul (apow (13, 19), E(2), 19);
  same ('E_3 = alpha^12 E_2 + alpha^13 E_1', [enames([t1, t2], 19), ' ', enames(bitxor (t1, t2), 19)], 'a^6 a^10 a^7');
  E3 = dft2 (word_at ([0 5 10], 15), 19);
  same ('E for ones at 0, 5 and 10', jn (E3 ~= 0), '1 0 0 1 0 0 1 0 0 1 0 0 1 0 0');
  [~, C3] = bm2 ([E3, E3], 19);
  same ('its recursion: length, then Lambda', [num(lc_gcd (E3, 19, 2)), ' ', enames(C3, 19)], '3 a^0 0 0 a^0');
  A = dft2 (ones (1, 15), 19);
  same ('all fifteen ones: Lambda = 1 - x^15, spectrum', enames (A, 19), 'a^0 0 0 0 0 0 0 0 0 0 0 0 0 0 0');
  sn ('linear complexity of the all-ones spectrum (1, 0, ..., 0)', lc_gcd (A, 19, 2), 15);
  sn ('degree of 1 - x^15', pdeg ([1, zeros(1, 14), 1]), 15);
  W = low_weight_words (15, 3);
  V = dft2 (W, 19);
  ok = true;
  for k = 1:rows (W)
    ok = ok && lc_gcd (V(k, :), 19, 2) == sum (W(k, :));
  end
  require (sprintf ('linear complexity = weight for all %d binary words of weight <= 3', rows (W)), ok);
  W5 = gf5_words ();
  V5 = dftp (W5, 2, 5);
  ok = true;
  for k = 1:625
    ok = ok && lc_gcd (V5(k, :), 0, 5) == sum (W5(k, :) ~= 0);
  end
  require ('linear complexity = weight for all 625 words over GF(5)', ok);
end

function check_spectral_codes ()
  section ('The spectral view of cyclic codes');
  m1 = [1 1 0 0 1];
  m3 = [1 1 1 1 1];
  gp = mod (conv (m1, m3), 2);
  same ('M_1 times M_3 = g', sprintf ('%d', fliplr (gp)), '111010001');
  g = gbch ();
  same ('support of g', jn (find (g) - 1), '0 4 6 7 8');
  Gs = dft2 (g, 19);
  same ('spectrum of g, j = 0..14', enames (Gs, 19), 'a^0 0 0 0 0 a^10 0 a^11 0 0 a^5 a^13 0 a^14 a^7');
  same ('zero frequencies of g', jn (find (Gs == 0) - 1), '1 2 3 4 6 8 9 12');
  same ('V_10 = V_5^2, V_14 = V_7^2', enames ([gmul(Gs(6), Gs(6), 19), gmul(Gs(8), Gs(8), 19)], 19), 'a^5 a^7');
  sn ('free bits: cosets {0}, {5, 10}, {7, 14, 13, 11}', 1 + 2 + 4, 7);
  code = zeros (128, 15);
  gp9 = poly_word (bin2dec ('111010001'), 9);
  for m = 0:127
    code(m + 1, :) = mod (conv (poly_word (m, 7), gp9), 2);
  end
  wts = sum (code(2:end, :), 2);
  sn ('smallest weight among the 127 nonzero codewords', min (wts), 5);
  sn ('codewords of weight 5', sum (wts == 5), 18);
  S = dft2 (code, 19);
  require ('every codeword''s spectrum vanishes at 1, 2, 3, 4', all (all (S(:, 2:5) == 0)));
  section ('Reed-Solomon codes by consecutive spectral zeros: RS(7, 3) over GF(8)');
  [a, b, c] = ndgrid (0:7, 0:7, 0:7);
  spec = [a(:), zeros(512, 4), b(:), c(:)];
  wt = sum (idft2 (spec, 11) ~= 0, 2);
  ws = unique (wt).';
  parts = arrayfun (@(w) sprintf ('%d:%d', w, sum (wt == w)), ws, 'UniformOutput', false);
  same ('weight distribution of RS(7, 3)', strjoin (parts, ' '), '0:1 5:147 6:147 7:217');
  sn ('A_5 = C(7, 5) times 7', nchoosek (7, 5) * 7, 147);
  sn ('codewords in all', numel (wt), 512);
  same ('V = (0, 0, 0, 0, 0, 1, 0) gives c_i = alpha^2i', enames (idft2 ([0 0 0 0 0 1 0], 11), 11), 'a^0 a^2 a^4 a^6 a^1 a^3 a^5');
  same ('-5 and -6 modulo 7', jn ([mod(-5, 7), mod(-6, 7)]), '2 1');
  C = idft2 (spec, 11);
  Pv = zeros (512, 7);
  for i = 0:6
    Pv(:, i + 1) = bitxor (a(:), bitxor (gmul (c(:), apow (i, 11), 11), gmul (b(:), apow (2 * i, 11), 11)));
  end
  require ('every codeword lists P(alpha^i) for P(x) = V_0 + V_6 x + V_5 x^2', isequal (C, Pv));
end

function check_syndromes ()
  section ('Syndromes are spectrum components');
  E = dft2 (word_at ([3 10], 15), 19);
  S = E(2:5);
  same ('S_1, S_2, S_3, S_4', enames (S, 19), 'a^12 a^9 a^7 a^3');
  same ('S_1^2 and S_2^2', enames (gmul (S(1:2), S(1:2), 19), 19), 'a^9 a^3');
  a = gmul (S(2), S(2), 19);
  b = gmul (S(1), S(3), 19);
  D = bitxor (a, b);
  same ('D = S_2^2 + S_1 S_3 = alpha^18 + alpha^19', [enames([a, b], 19), ' ', enames(D, 19)], 'a^3 a^4 a^7');
  a1 = gmul (S(3), S(2), 19);
  b1 = gmul (S(1), S(4), 19);
  n1 = bitxor (a1, b1);
  same ('numerator of Lambda_1: S_3 S_2 + S_1 S_4', [enames([a1, b1], 19), ' ', enames(n1, 19)], 'a^1 a^0 a^4');
  a2 = gmul (S(2), S(4), 19);
  b2 = gmul (S(3), S(3), 19);
  n2 = bitxor (a2, b2);
  same ('numerator of Lambda_2: S_2 S_4 + S_3^2', [enames([a2, b2], 19), ' ', enames(n2, 19)], 'a^12 a^14 a^5');
  Di = ginv (D, 19);
  same ('Lambda_1 and Lambda_2', enames ([gmul(n1, Di, 19), gmul(n2, Di, 19)], 19), 'a^12 a^13');
  [~, C] = bm2 (S, 19);
  same ('Berlekamp-Massey on S_1..S_4', enames (C, 19), 'a^0 a^12 a^13');
  X = apow (3, 19);
  Y = apow (10, 19);
  s = bitxor (X, Y);
  same ('X + Y, XY, XY (X + Y)^2 for X = alpha^3, Y = alpha^10', ...
        enames ([s, gmul(X, Y, 19), gmul(gmul(X, Y, 19), gmul(s, s, 19), 19)], 19), 'a^12 a^13 a^7');
  ok = true;
  for ia = 0:13
    for ib = ia + 1:14
      X = apow (ia, 19);
      Y = apow (ib, 19);
      s = bitxor (X, Y);
      XY = gmul (X, Y, 19);
      T = bitxor (apow (ia * (0:4), 19), apow (ib * (0:4), 19));
      Dp = bitxor (gmul (T(3), T(3), 19), gmul (T(2), T(4), 19));
      ok = ok && Dp ~= 0 && Dp == gmul (XY, gmul (s, s, 19), 19);
      ok = ok && bitxor (gmul (T(4), T(3), 19), gmul (T(2), T(5), 19)) == gmul (Dp, s, 19);
      ok = ok && bitxor (gmul (T(3), T(5), 19), gmul (T(4), T(4), 19)) == gmul (Dp, XY, 19);
    end
  end
  require ('D = XY (X + Y)^2 is nonzero, Lambda = (X + Y, XY), all 105 pairs', ok);
  T = apow (3 * (0:4), 19);
  same ('one error at 3: S_1, S_2, S_3, then D', ...
        [enames(T(2:4), 19), ' ', enames(bitxor(gmul(T(3), T(3), 19), gmul(T(2), T(4), 19)), 19)], 'a^3 a^6 a^9 0');
  ok = true;
  for ia = 0:14
    ok = ok && bitxor (gmul (apow (2 * ia, 19), apow (2 * ia, 19), 19), gmul (apow (ia, 19), apow (3 * ia, 19), 19)) == 0;
    for j = 1:3
      ok = ok && gmul (apow (ia, 19), apow (ia * j, 19), 19) == apow (ia * (j + 1), 19);
    end
  end
  require ('D = 0 and S_(j+1) = X S_j for all 15 single errors', ok);
  ext = extend (S, [1, apow(12, 19), apow(13, 19)]);
  same ('E_1..E_15 by recursive extension', enames (ext, 19), 'a^12 a^9 a^7 a^3 a^10 a^14 a^7 a^6 a^11 a^5 a^11 a^13 a^13 a^14 0');
  same ('E_5 = alpha^12 alpha^3 + alpha^13 alpha^7 = 1 + alpha^5', ...
        [dec2bin(bitxor(1, apow(5, 19)), 4), ' ', enames(ext(5), 19)], '0111 a^10');
  same ('E_15 = alpha^26 + alpha^26', ...
        enames (bitxor (gmul (apow (12, 19), ext(14), 19), gmul (apow (13, 19), ext(13), 19)), 19), '0');
  e = idft2 ([ext(15), ext(1:14)], 19);
  same ('inverse transform of the extended spectrum: ones at', jn (find (e) - 1), '3 10');
  same ('and it is binary', jn (unique (e)), '0 1');
  c = gbch ();
  P = low_weight_words (15, 2);
  R = bitxor (repmat (c, rows (P), 1), P);
  RS = dft2 (R, 19);
  Ext = zeros (rows (P), 15);
  ok = true;
  for k = 1:rows (P)
    [L, lam] = bm2 (RS(k, 2:5), 19);
    ok = ok && L == sum (P(k, :));
    Ext(k, :) = extend (RS(k, 2:5), lam);
  end
  est = idft2 ([Ext(:, 15), Ext(:, 1:14)], 19);
  ok = ok && isequal (bitxor (R, est), repmat (c, rows (P), 1));
  require (sprintf ('the transform decoder corrects all %d patterns of <= 2 errors', rows (P)), ok);
end

function check_fast ()
  section ('Fast transforms: Good-Thomas for n = 15 = 3 x 5');
  [I2, I1] = meshgrid (0:4, 0:2);
  same ('input map i = 5 i1 + 3 i2, rows i1 = 0, 1, 2', rows_joined (mod (5 * I1 + 3 * I2, 15)), '0 3 6 9 12 | 5 8 11 14 2 | 10 13 1 4 7');
  same ('output map j = 10 j1 + 6 j2, rows j1 = 0, 1, 2', rows_joined (mod (10 * I1 + 6 * I2, 15)), '0 6 12 3 9 | 10 1 7 13 4 | 5 11 2 8 14');
  same ('50, 30, 18 modulo 15', jn (mod ([50 30 18], 15)), '5 0 3');
  [i1, i2, j1, j2] = ndgrid (0:2, 0:4, 0:2, 0:4);
  require ('ij = 5 i1 j1 + 3 i2 j2 modulo 15 for all 225 pairs', ...
           isequal (mod ((5 * i1 + 3 * i2) .* (10 * j1 + 6 * j2), 15), mod (5 * i1 .* j1 + 3 * i2 .* j2, 15)));
  same ('orders of alpha^5 and alpha^3', jn ([gorder(apow (5, 19), 19), gorder(apow (3, 19), 19)]), '3 5');
  same ('orders of alpha^9 and alpha^7 in GF(64)', jn ([gorder(apow (9, 67), 67), gorder(apow (7, 67), 67)]), '7 9');
  ns = [15 63 255 1023];
  fs = {[3 5], [7 9], [3 5 17], [3 11 31]};
  stated = {'225 120 0.533', '3969 1008 0.254', '65025 6375 0.098', '1046529 46035 0.044'};
  for k = 1:4
    n = ns(k);
    f = fs{k};
    label = sprintf ('n = %d: n^2, then n times (%s), ratio', n, strjoin (arrayfun (@num, f, 'UniformOutput', false), ' + '));
    same (label, sprintf ('%d %d %.3f', n * n, n * sum (f), sum (f) / n), stated{k});
  end
  same ('nontrivial products: (n - 1)^2 against 3 x 16 + 5 x 4', jn ([14 * 14, 3 * 16 + 5 * 4]), '196 68');
  [X, W, Y, V] = good_thomas (gbch ());
  same ('g in the 3 by 5 array, rows i1 = 0, 1, 2', rows_joined (X), '1 0 1 0 0 | 0 1 0 0 0 | 0 0 0 1 1');
  same ('row 0 after length-5 transforms', enames (W(1, :), 19), '0 a^13 a^11 a^14 a^7');
  same ('row 1 after length-5 transforms', enames (W(2, :), 19), 'a^0 a^3 a^6 a^9 a^12');
  same ('row 2 after length-5 transforms', enames (W(3, :), 19), '0 a^8 a^1 a^4 a^2');
  same ('1 + alpha^6, alpha^9 + alpha^12', ...
        [dec2bin(bitxor(1, apow(6, 19)), 4), ' ', dec2bin(bitxor(apow(9, 19), apow(12, 19)), 4)], '1101 0101');
  same ('after length-3 transforms, rows j1 = 0, 1, 2', ...
        strjoin ({enames(Y(1, :), 19), enames(Y(2, :), 19), enames(Y(3, :), 19)}, ' | '), ...
        'a^0 0 0 0 0 | a^5 0 a^11 a^14 0 | a^10 a^13 0 0 a^7');
  require ('Good-Thomas agrees with the direct transform of g', isequal (V, dft2 (gbch (), 19)));
  T = test_words ();
  D = dft2 (T, 19);
  ok = true;
  for k = 1:rows (T)
    [~, ~, ~, Vk] = good_thomas (T(k, :));
    ok = ok && isequal (Vk, D(k, :));
  end
  require ('Good-Thomas agrees with the direct transform on 240 distinct words', ok);
  pairs = arrayfun (@(i) sprintf ('%d %d', mod (i, 3), mod (i, 3)), [0 3 6], 'UniformOutput', false);
  same ('n = 9: i = 0, 3, 6 modulo 3 and modulo 3', strjoin (pairs, ' | '), '0 0 | 0 0 | 0 0');
  [i1, i2] = ndgrid (0:2, 0:2);
  require ('i = 3 i1 + i2 reaches each of 0..8 once', isequal (sort (3 * i1(:) + i2(:)).', 0:8));
  [i1, i2, j1, j2] = ndgrid (0:2, 0:2, 0:2, 0:2);
  lhs = (3 * i1(:) + i2(:)) .* (j1(:) + 3 * j2(:));
  rhs = 3 * i1(:) .* j1(:) + i2(:) .* j1(:) + 3 * i2(:) .* j2(:);
  require ('ij = 3 i1 j1 + i2 j1 + 3 i2 j2 modulo 9, all 81 index sets', all (mod (lhs - rhs, 9) == 0));
end

function check_worked ()
  section ('Worked example: a length-7 transform over GF(8)');
  g = [1 1 0 1 0 0 0];
  Gs = dft2 (g, 11);
  same ('spectrum of 1 + x + x^3, j = 0..6', enames (Gs, 11), 'a^0 0 0 a^4 0 a^2 a^1');
  x = xorsum ([1, apow(3, 11), apow(9, 11)]);
  same ('G_3 = 1 + alpha^3 + alpha^9', [dec2bin(x, 3), ' ', enames(x, 11)], '110 a^4');
  same ('G_6 = G_3^2 and G_5 = G_6^2', enames ([gmul(Gs(4), Gs(4), 11), gmul(Gs(7), Gs(7), 11)], 11), 'a^1 a^2');
  same ('cyclotomic cosets of 2 modulo 7', cosets_joined (cosets (2, 7)), '0 | 1 2 4 | 3 6 5');
  same ('g_0 and g_2 from the inverse transform', ...
        [dec2bin(xorsum ([1, apow([4 2 1], 11)]), 3), ' ', dec2bin(xorsum ([1, apow([12 6 3], 11)]), 3)], '001 000');
  same ('inverse transform of the spectrum', jn (idft2 (Gs, 11)), '1 1 0 1 0 0 0');

  section ('Worked example: encoding Reed-Solomon in the frequency domain');
  c = idft2 ([1, 0, 0, 0, 0, 1, apow(3, 11)], 11);
  same ('c for (V_0, V_5, V_6) = (1, 1, alpha^3)', enames (c, 11), 'a^3 a^3 0 a^0 a^1 0 a^1');
  sn ('its weight', sum (c ~= 0), 5);
  same ('c_1 = 1 + alpha^2 + alpha^4', dec2bin (xorsum ([1, apow([2 4], 11)]), 3), '011');
  same ('c_2 = 1 + alpha^4 + alpha^5', dec2bin (xorsum ([1, apow([4 5], 11)]), 3), '000');
  same ('c(alpha) = alpha^4 + alpha^5 + 1', dec2bin (xorsum ([apow([4 5], 11), 1]), 3), '000');
  same ('spectrum of c', enames (dft2 (c, 11), 11), 'a^0 0 0 0 0 a^0 a^3');

  section ('Worked example: Blahut''s theorem on a weight-three word');
  E = dft2 (word_at ([1 4 9], 15), 19);
  same ('E for ones at 1, 4 and 9, j = 0..14', enames (E, 19), 'a^0 a^7 a^14 a^3 a^13 a^0 a^6 a^11 a^11 a^9 a^0 a^13 a^12 a^14 a^7');
  s1 = xorsum (apow ([1 4 9], 19));
  s2 = xorsum (apow ([5 10 13], 19));
  s3 = apow (14, 19);
  same ('alpha + alpha^4 + alpha^9', [dec2bin(s1, 4), ' ', enames(s1, 19)], '1011 a^7');
  same ('alpha^5 + alpha^10 + alpha^13', [dec2bin(s2, 4), ' ', enames(s2, 19)], '1100 a^6');
  [~, C] = bm2 ([E, E], 19);
  same ('Berlekamp-Massey on two periods', [num(lc_gcd (E, 19, 2)), ' ', enames(C, 19)], '3 a^0 a^7 a^6 a^14');
  e3 = xorsum ([gmul(s1, E(3), 19), gmul(s2, E(2), 19), gmul(s3, E(1), 19)]);
  same ('E_3 = alpha^21 + alpha^13 + alpha^14', [dec2bin(xorsum (apow ([6 13 14], 19)), 4), ' ', enames(e3, 19)], '1000 a^3');
  e4 = xorsum ([gmul(s1, E(4), 19), gmul(s2, E(3), 19), gmul(s3, E(2), 19)]);
  same ('E_4 = alpha^10 + alpha^20 + alpha^21', enames (e4, 19), 'a^13');
  same ('E_5 = alpha^5 + alpha^20 + alpha^45', enames (xorsum (apow ([5 20 45], 19)), 19), 'a^0');

  section ('Worked example: decoding a single error by transform');
  E11 = dft2 (word_at (11, 15), 19);
  same ('S_1..S_4 for an error at 11', enames (E11(2:5), 19), 'a^11 a^7 a^3 a^14');
  same ('D = S_2^2 + S_1 S_3', enames (bitxor (gmul (E11(3), E11(3), 19), gmul (E11(2), E11(4), 19)), 19), '0');
  lam1 = gmul (E11(3), ginv (E11(2), 19), 19);
  same ('Lambda_1 = S_2 / S_1, Lambda_1 S_2, Lambda_1 S_3', ...
        enames ([lam1, gmul(lam1, E11(3), 19), gmul(lam1, E11(4), 19)], 19), 'a^11 a^3 a^14');
  ext = extend (E11(2:5), [1, lam1]);
  same ('E_5 and E_15 by recursive extension', enames ([ext(5), ext(15)], 19), 'a^10 a^0');
  e = idft2 ([ext(15), ext(1:14)], 19);
  same ('inverse transform: ones at', jn (find (e) - 1), '11');
  same ('1 + alpha^11 x at x = alpha^4', enames (bitxor (1, gmul (lam1, apow (4, 19), 19)), 19), '0');

  section ('Worked example: a Good-Thomas transform of length 15');
  [~, W, Y] = good_thomas (gbch ());
  same ('V_5 from row j1 = 2, column j2 = 0', [num(mod (10 * 2 + 6 * 0, 15)), ' ', enames(Y(3, 1), 19)], '5 a^10');
  same ('V_1 from row j1 = 1, column j2 = 1', [num(mod (10 + 6, 15)), ' ', enames(Y(2, 2), 19)], '1 0');
  same ('W_0,1 + W_1,1 alpha^5 + W_2,1 alpha^10', ...
        enames ([W(1, 2), gmul(W(2, 2), apow(5, 19), 19), gmul(W(3, 2), apow(10, 19), 19)], 19), 'a^13 a^8 a^3');
  same ('alpha^13 + alpha^8 + alpha^3', dec2bin (xorsum (apow ([13 8 3], 19)), 4), '0000');
end

function check_exercises ()
  section ('Exercises');
  same ('powers of 3 modulo 7', jn (arrayfun (@(k) powmodp (3, k, 7), 0:6)), '1 3 2 6 4 5 1');
  V7 = dftp ([1 1 0 0 0 0], 3, 7);
  same ('GF(7), n = 6: transform of (1, 1, 0, 0, 0, 0)', jn (V7), '2 4 3 0 5 6');
  same ('3^-1 and 1/6 in GF(7)', jn ([powmodp(3, 5, 7), powmodp(6, 5, 7)]), '5 6');
  w = arrayfun (@(j) powmodp (5, j, 7), 0:5);
  same ('3^-j, j = 0..5', jn (w), '1 5 4 6 2 3');
  s = sum (V7 .* w);
  same ('sum of V_j 3^-j, then 6 times it mod 7', jn ([s, mod(s, 7), mod(6 * s, 7)]), '62 6 1');
  same ('inverse transform', jn (idftp (V7, 3, 7)), '1 1 0 0 0 0');
  g = gbch ();
  G = dft2 (g, 19);
  same ('V_0 of g = weight of g modulo 2', jn ([G(1), mod(sum (g), 2)]), '1 1');
  sn ('Hamming (15, 11): free bits outside C_1', 15 - 4, 11);
  sn ('1 + 4 + 2 + 4', 1 + 4 + 2 + 4, 11);
  H = dft2 (poly_word (19, 15), 19);
  same ('zeros of the spectrum of x^4 + x + 1', jn (find (H == 0) - 1), '1 2 4 8');
  same ('U = transform of the shifted word (2, 1, 3, 0)', jn (dftp ([2 1 3 0], 2, 5)), '1 1 4 2');
  same ('omega^j V_j', jn (mod (arrayfun (@(j) powmodp (2, j, 5), 0:3) .* [1 3 1 4], 5)), '1 1 4 2');
  E6 = dft2 (word_at (6, 15), 19);
  same ('single error at 6: E_j for j = 0..4', enames (E6(1:5), 19), 'a^0 a^6 a^12 a^3 a^9');
  [~, C] = bm2 ([E6, E6], 19);
  same ('its recursion', [num(lc_gcd (E6, 19, 2)), ' ', enames(C, 19)], '1 a^0 a^6');
  S = dft2 (word_at ([0 1], 15), 19);
  S = S(2:5);
  same ('errors at 0 and 1: S_1..S_4', enames (S, 19), 'a^4 a^8 a^14 a^1');
  D = bitxor (gmul (S(2), S(2), 19), gmul (S(1), S(3), 19));
  n1 = bitxor (gmul (S(3), S(2), 19), gmul (S(1), S(4), 19));
  n2 = bitxor (gmul (S(2), S(4), 19), gmul (S(3), S(3), 19));
  same ('D and the two numerators', enames ([D, n1, n2], 19), 'a^9 a^13 a^10');
  Di = ginv (D, 19);
  same ('Lambda_1 and Lambda_2', enames ([gmul(n1, Di, 19), gmul(n2, Di, 19)], 19), 'a^4 a^1');
  s = bitxor (1, apow (1, 19));
  same ('X + Y, XY, XY (X + Y)^2 for X = 1, Y = alpha', ...
        enames ([s, apow(1, 19), gmul(apow(1, 19), gmul(s, s, 19), 19)], 19), 'a^4 a^1 a^9');
  same ('n = 63: 63 x 63 and 63 x (7 + 9)', jn ([63 * 63, 63 * 16]), '3969 1008');
end


check_opening ();
check_definition ();
check_evaluation ();
check_convolution ();
check_conjugacy ();
check_blahut ();
check_spectral_codes ();
check_syndromes ();
check_fast ();
check_worked ();
check_exercises ();
printf ('\nAll chapter 39 numbers reproduced.\n');
