% Reproduce every number in chapter 59 of Error Correction Coding,
% "BCH Codes", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch59_bch_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch59_bch_codes.py and prints the
% same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. The Python program keeps a word in one whole number. Words of
% length 63 and 73 do not fit in a double, so here a word or a polynomial is a
% row of zeros and ones whose entry i + 1 is the coefficient of x^i. A set of
% zeros is a row of n logical values in the same order. Bit strings print the
% highest power first.
%
% The counts of words by weight need speed, so there the row is cut into a low
% half of 37 bits and a high half, and each half is one double.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
  else
    s = strtrim (sprintf ('%d ', v));
  end
end

function same (label, computed, stated)
  c = jn (computed);
  s = jn (stated);
  printf ('  %-66s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, condition)
  if (condition)
    printf ('  %-66s holds\n', label);
  else
    printf ('  %-66s FAILS\n', label);
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

% Rows of bits

function s = bits (a)
  s = char (fliplr (a) + 48);
end

function a = row (s)
  a = fliplr (s - 48);
end

function a = word (positions, n)
  a = zeros (1, n);
  a(positions + 1) = 1;
end

function p = ones_of (a)
  p = find (a) - 1;
end

function a = remainder (a, g)
  % The remainder of a(x) modulo g(x), as a row of deg g entries.
  d = numel (g) - 1;
  for i = numel (a):-1:d + 1
    if (a(i))
      a(i - d:i) = mod (a(i - d:i) + g, 2);
    end
  end
  a = a(1:d);
end

function q = quotient (a, g)
  d = numel (g) - 1;
  q = zeros (1, numel (a) - d);
  for i = numel (a):-1:d + 1
    if (a(i))
      q(i - d) = 1;
      a(i - d:i) = mod (a(i - d:i) + g, 2);
    end
  end
end

% Zeros

function c = coset (i, n)
  c = [];
  j = mod (i, n);
  while (! any (c == j))
    c(end + 1) = j;
    j = mod (2 * j, n);
  end
  c = sort (c);
end

function Z = zero_set (n, first, delta)
  Z = false (1, n);
  for i = first:first + delta - 2
    Z(coset (i, n) + 1) = true;
  end
end

function r = reach (Z, n)
  r = 1;
  while (Z(mod (r, n) + 1))
    r += 1;
  end
end

function m = order (n)
  m = numel (coset (1, n));
end

function [ex, lg, s] = field (n)
  % Exponent and logarithm tables, entry i + 1 for the argument i, and the step from alpha to beta.
  persistent T = struct ();
  key = sprintf ('n%d', n);
  if (! isfield (T, key))
    known = [15 4 19; 17 8 285; 21 6 67; 23 11 2053; 31 5 37; 33 10 1033; 63 6 67; 73 9 529];
    m = known(known(:, 1) == n, 2);
    p = known(known(:, 1) == n, 3);
    q = 2 ^ m;
    e = zeros (1, q - 1);
    l = zeros (1, q);
    v = 1;
    for i = 0:q - 2
      e(i + 1) = v;
      l(v + 1) = i;
      v = 2 * v;
      if (v >= q)
        v = bitxor (v, p);
      end
    end
    T.(key) = struct ('e', e, 'l', l, 's', (q - 1) / n);
  end
  ex = T.(key).e;
  lg = T.(key).l;
  s = T.(key).s;
end

function v = fold (list)
  v = 0;
  for a = list
    v = bitxor (v, a);
  end
end

function v = value (c, i, n)
  % c(beta^i) as a field element.
  [ex, ~, s] = field (n);
  v = fold (ex(mod (i * ones_of (c) * s, numel (ex)) + 1));
end

function g = generator (Z, n)
  % The product of (x - beta^i) over the zeros in Z.
  [ex, lg, s] = field (n);
  N = numel (ex);
  g = 1;
  for i = ones_of (Z)
    r = mod (i * s, N);
    low = zeros (size (g));
    k = g > 0;
    low(k) = ex(mod (lg(g(k) + 1) + r, N) + 1);
    g = bitxor ([0 g], [low 0]);
  end
  if (any (g > 1))
    error ('the zeros are not closed under doubling');
  end
end

function g = minimal (i, n)
  Z = false (1, n);
  Z(coset (i, n) + 1) = true;
  g = generator (Z, n);
end

% GF(16)

function r = mul (a, b)
  [ex, lg] = field (15);
  if (a == 0 || b == 0)
    r = 0;
  else
    r = ex(mod (lg(a + 1) + lg(b + 1), 15) + 1);
  end
end

function r = pow (a, e)
  [ex, lg] = field (15);
  if (a == 0)
    r = 0;
  else
    r = ex(mod (lg(a + 1) * e, 15) + 1);
  end
end

function r = at (j)
  % alpha^j
  ex = field (15);
  r = ex(mod (j, 15) + 1);
end

function s = name (a)
  [~, lg] = field (15);
  if (a == 0)
    s = 'zero';
  else
    s = sprintf ('%d', lg(a + 1));
  end
end

function s = names (list)
  s = strjoin (arrayfun (@name, list, 'UniformOutput', false), ' ');
end

function d = determinant (M)
  if (isempty (M))
    d = 1;
    return;
  end
  d = 0;
  for j = 1:columns (M)
    keep = [1:j - 1, j + 1:columns(M)];
    d = bitxor (d, mul (M(1, j), determinant (M(2:end, keep))));
  end
end

function M = rows_at (positions, exponents)
  M = at (exponents(:) * positions);
end

% Distances

function c = popcount (v)
  persistent T = [];
  if (isempty (T))
    T = 0;
    for i = 1:19
      T = [T; T + 1];
    end
  end
  c = T(mod (v, 2 ^ 19) + 1) + T(floor (v / 2 ^ 19) + 1);
end

function P = pascal_rows (n)
  % Entry (i + 1, j + 1) is i choose j.
  P = zeros (n + 1);
  P(:, 1) = 1;
  for i = 2:n + 1
    P(i, 2:end) = P(i - 1, 2:end) + P(i - 1, 1:end - 1);
  end
end

function count = direct (g, n)
  % The number of codewords of each weight, by listing every codeword.
  k = n - numel (g) + 1;
  lo = 0;
  hi = 0;
  for i = 0:k - 1
    c = [zeros(1, i), g, zeros(1, n - numel (g) - i)];
    c = [c, zeros(1, 74 - n)];
    a = sum (c(1:37) .* 2 .^ (0:36));
    b = sum (c(38:74) .* 2 .^ (0:36));
    lo = [lo; bitxor(lo, a)];
    hi = [hi; bitxor(hi, b)];
  end
  count = accumarray (popcount (lo) + popcount (hi) + 1, 1, [n + 1, 1])';
end

function count = weights (g, n, upto)
  % The numbers of codewords of weight 0 to upto.
  k = n - numel (g) + 1;
  if (k <= n - k)
    count = direct (g, n)(1:upto + 1);
    return;
  end
  h = quotient ([1, zeros(1, n - 1), 1], g);
  dual = direct (fliplr (h), n);
  P = pascal_rows (n);
  count = zeros (1, upto + 1);
  used = find (dual) - 1;
  for j = 0:upto
    total = 0;
    for i = used
      s = max (0, j - n + i):min (i, j);
      total += dual(i + 1) * sum ((-1) .^ s .* P(i + 1, s + 1) .* P(n - i + 1, j - s + 1));
    end
    count(j + 1) = total / 2 ^ (n - k);
  end
end

function d = distance (g, n)
  k = n - numel (g) + 1;
  upto = n;
  if (k > n - k)
    upto = 8;
  end
  count = weights (g, n, upto);
  d = find (count(2:end), 1);
end

function out = family (n)
  % Rows of least delta, k and reach, and the zeros, one cell for each distinct narrow-sense code.
  out = {};
  last = [];
  for delta = 3:2:n - 1
    Z = zero_set (n, 1, delta);
    if (sum (Z) < n - 1 && (isempty (last) || any (Z != last)))
      out(end + 1, :) = {[delta, n - sum(Z), reach(Z, n)], Z};
      last = Z;
    end
  end
end

function r = checks (m, t)
  r = sum (zero_set (2 ^ m - 1, 1, 2 * t + 1));
end

function t = full_price (m)
  t = 1;
  while (checks (m, t + 1) == m * (t + 1))
    t += 1;
  end
end

% Two errors in the (15,7) code

function s = syndromes (r)
  s = [value(r, 1, 15), value(r, 3, 15)];
end

function [found, ok] = correct (r)
  s = syndromes (r);
  found = [];
  ok = true;
  if (s(1) == 0)
    ok = s(2) == 0;
    return;
  end
  [~, lg] = field (15);
  cube = pow (s(1), 3);
  if (s(2) == cube)
    found = lg(s(1) + 1);
    return;
  end
  p = mul (bitxor (s(2), cube), pow (s(1), 14));
  for j = 0:14
    if (bitxor (bitxor (at (2 * j), mul (s(1), at (j))), p) == 0)
      found(end + 1) = j;
    end
  end
  ok = numel (found) == 2;
end

% One error is easy, two are wanted

section ('One error is easy, two are wanted');
same ('alpha^0 + alpha^1 as a power of alpha', name (bitxor (at (0), at (1))), '4');
ham = minimal (1, 15);
same ('generator of the (15,11) Hamming code', bits (ham), '10011');
pairs = nchoosek (0:14, 2);
same ('double errors of length 15', rows (pairs), 105);
require ('each has the syndrome of a single error', all (bitxor (at (pairs(:, 1)'), at (pairs(:, 2)')) > 0));
two = word ([0 1], 15);
one = word (4, 15);
require ('with alpha^2 added the pair 0, 1 still looks like 4', value (two, 1, 15) == value (one, 1, 15) && value (two, 2, 15) == value (one, 2, 15));
same ('exponents of the word 11 at alpha^3 and of x^4 at alpha^3', names ([value(two, 3, 15), value(one, 3, 15)]), '14 12');
same ('patterns of at most two errors', 1 + 15 + 105, 121);
patterns = [{[]}, num2cell(0:14), num2cell(pairs, 2)'];
seen = zeros (numel (patterns), 2);
for i = 1:numel (patterns)
  seen(i, :) = syndromes (word (patterns{i}, 15));
end
same ('different pairs of values at alpha and alpha^3', rows (unique (seen, 'rows')), 121);

section ('The bound on a small case');
M = rows_at ([0 1 4], 1:3);
same ('exponents in the row for alpha', names (M(1, :)), '0 1 4');
same ('exponents in the row for alpha^2', names (M(2, :)), '0 2 8');
same ('exponents in the row for alpha^3', names (M(3, :)), '0 3 12');
order6 = [1 2 3; 1 3 2; 2 1 3; 2 3 1; 3 1 2; 3 2 1];
products = zeros (1, 6);
for i = 1:6
  products(i) = mul (M(1, order6(i, 1)), mul (M(2, order6(i, 2)), M(3, order6(i, 3))));
end
same ('exponents of the six products', names (products), '14 11 13 9 7 6');
same ('the determinant', name (determinant (M)), '10');
same ('the three sums of two locators', names ([bitxor(at (0), at (1)), bitxor(at (0), at (4)), bitxor(at (1), at (4))]), '4 1 0');
same ('the word x^4 + x + 1 at alpha^3', name (value (word ([0 1 4], 15), 3, 15)), '5');
quads = nchoosek (0:14, 4);
good = true;
for i = 1:rows (quads)
  good = good && determinant (rows_at (quads(i, :), 1:4)) != 0;
end
require ('every 4 by 4 determinant of rows 1 to 4 is nonzero', good);
same ('choices of four columns', rows (quads), 1365);
triples = nchoosek (0:14, 3);
bad = 0;
for i = 1:rows (triples)
  bad += determinant (rows_at (triples(i, :), [1 2 4])) == 0;
end
same ('zero 3 by 3 determinants with rows 1, 2 and 4', bad, 35);
same ('words of weight 3 in the Hamming code', weights (ham, 15, 15)(4), 35);

section ('Even powers come free');
good = true;
for c = 0:7:2 ^ 15 - 1
  r = bitget (c, 1:15);
  for i = [1 3]
    good = good && value (r, 2 * i, 15) == pow (value (r, i, 15), 2);
  end
end
require ('c(a^2i) = c(a^i)^2 for all words of length 15 and i = 1, 3', good);
same ('coset of 1 modulo 15', coset (1, 15), '1 2 4 8');
same ('coset of 3 modulo 15', coset (3, 15), '3 6 9 12');
same ('coset of 5 modulo 15', coset (5, 15), '5 10');

section ('Narrow-sense codes of length 15 and 31');
small = {1, '10011'; 3, '11111'; 5, '111'};
for i = 1:rows (small)
  same (sprintf ('minimal polynomial of alpha^%d in GF(16)', small{i, 1}), bits (minimal (small{i, 1}, 15)), small{i, 2});
end
small = {1, '100101'; 3, '111101'; 5, '110111'; 7, '101111'; 11, '111011'};
for i = 1:rows (small)
  same (sprintf ('minimal polynomial of alpha^%d in GF(32)', small{i, 1}), bits (minimal (small{i, 1}, 31)), small{i, 2});
end
stated = {15, {[3 11 3 3], '10011'; [5 7 5 5], '111010001'; [7 5 7 7], '10100110111'};
          31, {[3 26 3 3], '100101'; [5 21 5 5], '11101101001'; [7 16 7 7], '1000111110101111';
               [9 11 11 11], '101100010011011010101'; [13 6 15 15], '11001011011110101000100111'}};
for q = 1:2
  n = stated{q, 1};
  list = stated{q, 2};
  codes = family (n);
  if (rows (codes) != rows (list))
    error ('the number of codes differs');
  end
  for i = 1:rows (list)
    v = codes{i, 1};
    g = generator (codes{i, 2}, n);
    same (sprintf ('(%d,%d): least delta, k, reach, true distance', n, v(2)), [v, distance(g, n)], list{i, 1});
    same (sprintf ('(%d,%d): generator', n, v(2)), bits (g), list{i, 2});
  end
end
Z = zero_set (31, 1, 9);
same ('zeros of the (31,11) code from 1 on', find (Z(2:12)), '1 2 3 4 5 6 7 8 9 10');
w = weights (generator (zero_set (31, 1, 7), 31), 31, 31);
same ('t = 3 at length 31: weights 7, 8, 11, 12, 15, 16', w([7 8 11 12 15 16] + 1), '155 465 5208 8680 18259 18259');

section ('The (15,7) code by hand');
G15 = generator (zero_set (15, 1, 5), 15);
sent = row ('101100100011110');
same ('generator', bits (G15), '111010001');
w = weights (G15, 15, 15);
same ('weights 0, 5, 6, 7, 8, 9, 10, 15', w([0 5 6 7 8 9 10 15] + 1), '1 18 30 15 15 30 18 1');
u = sent(9:15);
same ('message', bits (u), '1011001');
same ('remainder of x^8 u(x) modulo g(x)', bits (remainder ([zeros(1, 8), u], G15)), '00011110');
same ('codeword', bits (sent), '101100100011110');
require ('the codeword is a multiple of g(x)', ! any (remainder (sent, G15)));
r = mod (sent + word ([3 11], 15), 2);
same ('received with positions 3 and 11 flipped', bits (r), '101000100010110');
same ('ones of the received word', ones_of (r), '1 2 4 8 12 14');
s = syndromes (r);
same ('S1 and S3 as powers of alpha', names (s), '5 1');
cube = pow (s(1), 3);
p = mul (bitxor (s(2), cube), pow (s(1), 14));
same ('S1^3, S3 + S1^3 and the product of the locators', names ([cube, bitxor(s(2), cube), p]), '0 4 14');
trial = zeros (1, 15);
for j = 0:14
  trial(j + 1) = bitxor (bitxor (at (2 * j), mul (s(1), at (j))), p);
end
same ('the quadratic at alpha^0 to alpha^7', names (trial(1:8)), '11 0 0 zero 5 14 3 12');
same ('the quadratic at alpha^8 to alpha^14', names (trial(9:15)), '5 3 11 zero 10 12 10');
same ('positions found', correct (r), '3 11');
good = true;
for i = 1:numel (patterns)
  [f, ok] = correct (word (patterns{i}, 15));
  good = good && ok && numel (f) == numel (patterns{i}) && all (f == patterns{i});
end
require ('every pattern of at most two errors is corrected', good);
same ('patterns of three errors', rows (triples), 455);
wrong = 0;
for i = 1:rows (triples)
  [~, ok] = correct (word (triples(i, :), 15));
  wrong += ok;
end
same ('of these, sent to a wrong codeword', wrong, 180);
same ('of these, detected', rows (triples) - wrong, 275);

section ('The price in check bits');
same ('check bits at length 63 for t = 1 to 5', arrayfun (@(t) checks (6, t), 1:5), '6 12 18 24 27');
same ('check bits at length 127 for t = 1 to 10', arrayfun (@(t) checks (7, t), 1:10), '7 14 21 28 35 42 49 56 56 63');
list = [4 2 7; 5 4 11; 6 4 39; 7 8 71; 8 8 191; 9 16 367; 10 16 863];
for i = 1:rows (list)
  m = list(i, 1);
  n = 2 ^ m - 1;
  t = full_price (m);
  same (sprintf ('m = %d: length, largest t that costs m t, k there', m), [n, t, n - checks(m, t)], [n, list(i, 2:3)]);
end

count = 1 + 1023 + nchoosek (1023, 2);
same ('patterns of at most two errors at length 1023, bits to number them', [count, ceil(log2 (count))], '523777 19');
same ('check bits at length 1023 for t = 2 and t = 5', [checks(10, 2), checks(10, 5)], '20 50');

section ('Designed and true distance');
light = {9, [0 13 19 21 26 38 41 42 52]; 11, [2 3 4 9 16 24 27 28 32 35 36];
         13, [1 4 5 6 16 17 20 24 26 33 38 41 42]; 15, [0 9 11 18 21 22 25 27 36 37 42 44 45 50 54]};
table = [3 57 3; 5 51 5; 7 45 7; 9 39 9; 11 36 11; 13 30 13; 15 24 15; 17 18 21; 23 16 23; 25 10 27; 29 7 31];
codes = family (63);
if (rows (codes) != rows (table))
  error ('the number of codes differs');
end
for i = 1:rows (table)
  v = codes{i, 1};
  Z = codes{i, 2};
  k = v(2);
  far = v(3);
  same (sprintf ('(63,%d): least delta, k, reach', k), v, table(i, :));
  if (min (k, 63 - k) <= 18)
    same (sprintf ('(63,%d): true distance, all words counted', k), distance (generator (Z, 63), 63), far);
  else
    c = word (light{[light{:, 1}] == far, 2}, 63);
    good = sum (c) == far;
    for j = ones_of (Z)
      good = good && value (c, j, 63) == 0;
    end
    require (sprintf ('(63,%d): the listed word of weight %d is a codeword', k, far), good);
  end
end

section ('Lengths that are not one less than a power of 2');
list = {[17 3], [8 15 9 3 5], '111010111'; [21 3], [6 3 15 3 3], '1010111'; [21 5], [6 3 12 5 5], '1110110011';
        [21 7], [6 3 6 7 7], '1010110011101111'; [23 3], [11 89 12 5 7], '101011100011';
        [33 3], [10 31 23 3 3], '11000100011'; [33 5], [10 31 13 5 10], '100001111010111100001';
        [73 3], [9 7 64 3 3], '1010011001'; [73 5], [9 7 55 5 6], ''};
for i = 1:rows (list)
  n = list{i, 1}(1);
  delta = list{i, 1}(2);
  Z = zero_set (n, 1, delta);
  g = generator (Z, n);
  m = order (n);
  same (sprintf ('length %d, delta %d: m, step, k, reach, true distance', n, delta), [m, (2 ^ m - 1) / n, n - sum(Z), reach(Z, n), distance(g, n)], list{i, 2});
  if (! isempty (list{i, 3}))
    same (sprintf ('length %d, delta %d: generator', n, delta), bits (g), list{i, 3});
  end
end
Z = zero_set (33, 29, 10);
same ('length 33 with 0 added: zeros 29 to 4, k, true distance', [sum(Z(mod (29:37, 33) + 1)), 33 - sum(Z), distance(generator (Z, 33), 33)], '9 12 10');
same ('coset of 1 modulo 21', coset (1, 21), '1 2 4 8 11 16');
same ('coset of 3 modulo 21', coset (3, 21), '3 6 12');
same ('minimal polynomials of beta and beta^3 at length 21', [bits(minimal (1, 21)), ' ', bits(minimal (3, 21))], '1010111 1101');
same ('coset of 1 modulo 23', coset (1, 23), '1 2 3 4 6 8 9 12 13 16 18');

section ('Worked examples and exercises');
Z = zero_set (15, 0, 6);
g = generator (Z, 15);
same ('(15,6) code from b = 0: zeros', ones_of (Z), '0 1 2 3 4 6 8 9 12');
same ('(15,6) code: k, true distance, generator', sprintf ('%d %d %s', 15 - sum (Z), distance (g, 15), bits (g)), '6 6 1001110011');
same ('length 127, t = 3: check bits and k', [checks(7, 3), 127 - checks(7, 3)], '21 106');
r = row ('110011010001001');
same ('second received word: ones', ones_of (r), '0 3 7 9 10 13 14');
same ('second received word: S1, S3', names (syndromes (r)), '7 6');
f = correct (r);
same ('second received word: positions flipped', f, '7');
c = mod (r + word (f, 15), 2);
same ('second received word: corrected', bits (c), '110011000001001');
require ('the corrected word is a codeword', ! any (remainder (c, G15)));
same ('determinant for positions 0, 2 and 5', name (determinant (rows_at ([0 2 5], 1:3))), '11');
same ('the sums for positions 0, 2 and 5', names ([bitxor(at (0), at (2)), bitxor(at (0), at (5)), bitxor(at (2), at (5))]), '8 10 1');
Z = zero_set (17, 15, 6);
g = generator (Z, 17);
same ('length 17 from b = 15, delta 6: zeros', ones_of (Z), '0 1 2 4 8 9 13 15 16');
same ('length 17 from b = 15: k, true distance, generator', sprintf ('%d %d %s', 17 - sum (Z), distance (g, 17), bits (g)), '8 6 1001111001');

section ('Tables and lists written out in the text');
same ('alpha^0 to alpha^7 as bits', strjoin (arrayfun (@(j) dec2bin (at (j), 4), 0:7, 'UniformOutput', false), ' '), '0001 0010 0100 1000 0011 0110 1100 1011');
same ('alpha^8 to alpha^14 as bits', strjoin (arrayfun (@(j) dec2bin (at (j), 4), 8:14, 'UniformOutput', false), ' '), '0101 1010 0111 1110 1111 1101 1001');
same ('quotient of x^8 u(x) by g(x)', bits (quotient ([zeros(1, 8), u], G15)), '1111110');
list = {7, 15, '7 11 13 14'; 1, 31, '1 2 4 8 16'; 3, 31, '3 6 12 17 24'; 5, 31, '5 9 10 18 20'; 7, 31, '7 14 19 25 28';
        9, 63, '9 18 36'; 1, 127, '1 2 4 8 16 32 64'; 3, 127, '3 6 12 24 48 65 96'; 5, 127, '5 10 20 33 40 66 80'};
for i = 1:rows (list)
  same (sprintf ('coset of %d modulo %d', list{i, 1}, list{i, 2}), coset (list{i, 1}, list{i, 2}), list{i, 3});
end
same ('generator 11111 at length 15: true distance', distance (minimal (3, 15), 15), 2);
five = 0;
inside = [];
for a = 1:127
  c = mod (conv (bitget (a, 1:7), G15), 2);
  if (sum (c) == 5)
    five += 1;
    inside = [inside; nchoosek(ones_of (c), 3)];
  end
end
same ('words of weight 5 in the (15,7) code, triples inside them', [five, rows(unique (inside, 'rows'))], '18 180');
same ('(31,21) cut to 21 bits and (127,113) cut to 73: k', [21 - checks(5, 2), 73 - checks(7, 2)], '11 59');

printf ('\nAll chapter 59 numbers reproduced.\n');
