% Reproduce every number in chapter 50 of Error Correction Coding,
% "Zeros, Idempotents and Cyclic Code Families", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch50_zeros_idempotents_and_cyclic_code_families.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch50_zeros_idempotents_and_cyclic_code_families.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary word of length n and a polynomial over GF(2) of degree
% below n are the same whole number, whose bit i is the coefficient of x^i, and
% every one is small enough for a double to hold exactly. A set of zeros is a
% row of n logical values, whose entry i + 1 says whether beta^i is a zero.
%
% The bounds are searched over whole tables at once: for a step c2, row s of a
% table lists the residues s, s + c2, s + 2 c2 and so on modulo n, and running
% sums along the rows count the members found and the members missing.

1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  if (isnumeric (s))
    s = jn (s);
  end
  printf ('  %-66s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    word = 'holds';
  else
    word = 'FAILS';
  end
  printf ('  %-66s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function s = jn (v)
  s = strtrim (sprintf ('%d ', v));
end

function s = bits (a, width = 1)
  s = dec2bin (a, width);
end

% Binary polynomials

function d = degree (a)
  d = -1;
  while (a >= 1)
    a = floor (a / 2);
    d++;
  end
end

function out = clmul (a, b)
  out = 0;
  while (b)
    if (mod (b, 2))
      out = bitxor (out, a);
    end
    a = 2 * a;
    b = floor (b / 2);
  end
end

function [a, q] = divide (a, g)
  q = 0;
  dg = degree (g);
  da = degree (a);
  while (da >= dg)
    q = q + 2 ^ (da - dg);
    a = bitxor (a, g * 2 ^ (da - dg));
    da = degree (a);
  end
end

function a = gcd2 (a, b)
  while (b)
    r = divide (a, b);
    a = b;
    b = r;
  end
end

function c = times (a, b, n)
  % a(x) b(x) with exponents taken modulo n, for n small enough that the
  % product of the two fits in a double.
  c = divide (clmul (a, b), 2 ^ n + 1);
end

function w = word (exponents)
  w = sum (2 .^ exponents);
end

function v = support (c)
  v = find (bitand (floor (c ./ 2 .^ (0:52)), 1)) - 1;
end

function w = popcount (c)
  persistent table
  if (isempty (table))
    table = 0;
    for i = 1:17
      table = [table, table + 1];
    end
  end
  p = 2 ^ 17;
  high = floor (c / p);
  top = floor (high / p);
  w = table(c - high * p + 1) + table(high - top * p + 1) + table(top + 1);
end

function r = reversed (a)
  r = bin2dec (fliplr (dec2bin (a)));
end

% Zeros

function C = cosets (n)
  seen = false (1, n);
  C = {};
  for i = 0:n - 1
    if (! seen(i + 1))
      c = i;
      j = mod (2 * i, n);
      while (j != i)
        c(end + 1) = j;
        j = mod (2 * j, n);
      end
      seen(c + 1) = true;
      C{end + 1} = sort (c);
    end
  end
end

function s = coset_text (n)
  s = strjoin (cellfun (@jn, cosets (n), 'UniformOutput', false), ' | ');
end

function Z = zset (n, leaders)
  % The union of the cosets with these smallest members, as n logical values.
  Z = false (1, n);
  for i = leaders
    j = i;
    do
      Z(j + 1) = true;
      j = mod (2 * j, n);
    until (j == i)
  end
end

function v = members (Z)
  v = find (Z) - 1;
end

function [ex, lg, s, m] = field (n)
  persistent T
  if (isempty (T))
    T = struct ();
  end
  key = sprintf ('n%d', n);
  if (! isfield (T, key))
    known = [7, 3, 11; 15, 4, 19; 17, 8, 285; 21, 6, 67; 23, 11, 2053; 31, 5, 37];
    row = known(known(:, 1) == n, :);
    m = row(2);
    ex = 1;
    for i = 2:2 ^ m - 1
      v = 2 * ex(end);
      if (v >= 2 ^ m)
        v = bitxor (v, row(3));
      end
      ex(end + 1) = v;
    end
    lg = zeros (1, 2 ^ m - 1);
    lg(ex) = 0:2 ^ m - 2;
    T.(key) = {ex, lg, (2 ^ m - 1) / n, m};
  end
  [ex, lg, s, m] = T.(key){:};
end

function v = value (c, i, n)
  % c(beta^i) as a field element, for each i of a row.
  [ex, ~, s] = field (n);
  v = zeros (size (i));
  for j = support (c)
    v = bitxor (v, ex(mod (i * j * s, numel (ex)) + 1));
  end
end

function Z = zerosof (c, n)
  Z = value (c, 0:n - 1, n) == 0;
end

function g = generator (Z, n)
  [ex, lg, s] = field (n);
  N = numel (ex);
  poly = 1;
  for i = members (Z)
    scaled = zeros (size (poly));
    nz = poly > 0;
    scaled(nz) = ex(mod (lg(poly(nz)) + i * s, N) + 1);
    poly = bitxor ([0, poly], [scaled, 0]);
  end
  g = word (find (poly) - 1);
end

% The bounds

function best = bounds (Z, n)
  persistent last first starts idx
  if (isempty (last) || last != n)
    last = n;
    units = find (gcd (1:n - 1, n) == 1);
    first = [];
    seen = false (1, n);
    for u = units
      if (! seen(u))
        first(end + 1) = u;
        v = u;
        while (! seen(v))
          seen([v, n - v]) = true;
          v = mod (2 * v, n);
        end
      end
    end
    second = units(units <= n / 2);
    [S, C] = ndgrid (0:n - 1, second);
    starts = S(:);
    idx = mod (starts + C(:) * (0:n - 1), n) + 1;
  end
  best = [1, 1, 1];
  for c1 = first
    good = Z;
    size1 = 1;
    while (any (good))
      best = max (best, size1 + 1);
      T = good(idx(good(starts + 1), :));
      found = cumsum (T, 2);
      missing = cumsum (! T, 2);
      best(2) = max (best(2), size1 + max (found(missing == 0)));
      best(3) = max (best(3), size1 + max (found(missing <= size1 - 1)));
      good = good & Z(mod ((0:n - 1) + size1 * c1, n) + 1);
      size1++;
    end
  end
end

% Distances

function c = span (g, k)
  c = 0;
  for j = 0:k - 1
    c = [c, bitxor(c, g * 2 ^ j)];
  end
end

function count = weights (g, n)
  k = n - degree (g);
  if (k > n - k)
    [~, h] = divide (2 ^ n + 1, g);
    dual = weights (reversed (h), n);
    count = zeros (1, n + 1);
    for j = 0:n
      total = 0;
      for i = find (dual) - 1
        kraw = 0;
        for s = max (0, j - (n - i)):min (i, j)
          kraw = kraw + (-1) ^ s * bincoeff (i, s) * bincoeff (n - i, j - s);
        end
        total = total + dual(i + 1) * round (kraw);
      end
      count(j + 1) = total / 2 ^ (n - k);
    end
    return
  end
  count = accumarray (popcount (span (g, k))' + 1, 1, [n + 1, 1])';
end

function d = distance (g, n)
  d = find (weights (g, n)(2:end), 1);
end

function [low, odd] = even_and_odd (g, n)
  % Least nonzero even weight and least odd weight of a code of odd length that
  % holds the all-ones word. The even-weight words go through in blocks.
  e = bitxor (g, 2 * g);
  k = n - degree (g) - 1;
  small = min (k, 16);
  L = span (e, small);
  H = span (e * 2 ^ small, k - small);
  low = n;
  high = 0;
  for h = H
    w = popcount (bitxor (L, h));
    high = max (high, max (w));
    w(w == 0) = n;
    low = min (low, min (w));
  end
  odd = n - high;
end

% Families

function v = squares (p)
  v = unique (mod ((1:p - 1) .^ 2, p));
end

function e = residue_idempotent (p)
  q = squares (p);
  e = word (q) + (mod (numel (q), 2) == 0);
end

function g = residue_generator (p)
  g = gcd2 (residue_idempotent (p), 2 ^ p + 1);
end

function d = root_bound (n, minus)
  d = 1;
  while (d * d - minus * (d - 1) < n)
    d = d + 2;
  end
end

function out = splittings (n)
  % One row of coset leaders for each splitting with 1 in S1, in the order of
  % the Python route, and the multipliers that give it.
  C = cosets (n)(2:end);
  lead = cellfun (@(c) c(1), C);
  sizes = cellfun (@numel, C);
  units = find (gcd (1:n - 1, n) == 1);
  units = units(units > 1);
  M = mod (units' * (1:n - 1), n);
  out = {};
  for r = 0:numel (C) - 1
    if (r == 0)
      picks = zeros (1, 0);
    else
      picks = nchoosek (2:numel (C), r);
    end
    picks = picks(sizes(1) + sum (reshape (sizes(picks), size (picks)), 2) == (n - 1) / 2, :);
    for i = 1:rows (picks)
      in = false (1, n - 1);
      in([C{[1, picks(i, :)]}]) = true;
      ok = all (reshape (in(M), size (M)) != in, 2);
      if (any (ok))
        out(end + 1, :) = {lead([1, picks(i, :)]), units(ok)};
      end
    end
  end
end

function s = splitting_text (F)
  s = strjoin (cellfun (@jn, F(:, 1), 'UniformOutput', false)', ' | ');
end

function R = reduce_on (R, order)
  for i = 1:numel (order)
    p = order(i) + 1;
    piv = i - 1 + find (R(i:end, p), 1);
    R([i, piv], :) = R([piv, i], :);
    hit = R(:, p) != 0;
    hit(i) = false;
    R(hit, :) = xor (R(hit, :), R(i, :));
  end
end

function e = idempotent (g, n)
  % The union of cosets whose zeros are those of g.
  want = zerosof (g, n);
  lead = cellfun (@(c) c(1), cosets (n));
  for r = 1:numel (lead)
    for pick = nchoosek (lead, r)'
      e = word (members (zset (n, pick')));
      if (isequal (zerosof (e, n), want))
        return
      end
    end
  end
  e = 0;
end

function out = trace_word (n)
  [ex, ~, s, m] = field (n);
  t = zeros (1, n);
  for i = 0:m - 1
    t = bitxor (t, ex(mod ((0:n - 1) * 2 ^ i * s, numel (ex)) + 1));
  end
  out = word (find (t) - 1);
end

function r = rotations (c, n)
  s = 2 .^ (0:n - 1);
  t = 2 .^ (n:-1:1);
  r = mod (c * s, 2 ^ n) + floor (c ./ t);
end

function s = counted (count)
  w = find (count) - 1;
  s = strtrim (sprintf ('%d:%d ', [w; count(w + 1)]));
end

function L = subsets (lead, rmax)
  % Every choice of at most rmax leaders, in order of size.
  L = {zeros(1, 0)};
  for r = 1:rmax
    picks = nchoosek (lead, r);
    for i = 1:rows (picks)
      L{end + 1} = picks(i, :);
    end
  end
end

section ('A word that is its own square, length 7');
e = word ([1, 2, 4]);
same ('x + x^2 + x^4 and its square', [bits(e, 7), ' ', bits(times (e, e, 7), 7)], '0010110 0010110');
same ('its zeros', members (zerosof (e, 7)), '1 2 4');
same ('its values at beta^0 to beta^6', value (e, 0:6, 7), '1 0 0 1 0 1 1');
same ('gcd with x^7 + 1', bits (gcd2 (e, 129)), '1011');
same ('weights 0 to 7 of the code it generates', weights (11, 7), '1 0 0 7 7 0 0 1');

section ('Zeros');
same ('cosets modulo 7', coset_text (7), '0 | 1 2 4 | 3 5 6');
parts = {};
for pick = subsets ([0, 1, 3], 3)
  Z = zset (7, pick{1});
  if (! all (Z))
    g = generator (Z, 7);
    parts{end + 1} = sprintf ('%s:%d:%d', bits (g), 7 - sum (Z), distance (g, 7));
  end
end
same ('generator, dimension and distance of each code of length 7', strjoin (parts, ' '), ...
      '1:7:1 11:6:2 1011:4:3 1101:4:3 11101:3:4 10111:3:4 1111111:1:7');
same ('cosets modulo 15', coset_text (15), '0 | 1 2 4 8 | 3 6 9 12 | 5 10 | 7 11 13 14');
Z = zset (15, [3, 5]);
g = generator (Z, 15);
same ('generator with zeros C3 and C5 at length 15', bits (g), '1011101');
same ('BCH, HT and Roos bounds, then the distance', [bounds(Z, 15), distance(g, 15)], '3 4 4 4');
[~, h] = divide (2 ^ 15 + 1, g);
D = zerosof (reversed (h), 15);
same ('zeros of its dual', members (D), '0 1 2 4 7 8 11 13 14');
require ('they are the negatives of the nonzeros', isequal (members (D), sort (mod (-members (! Z), 15))));

section ('The (17,9) code');
Z = zset (17, 1);
g = generator (Z, 17);
same ('zeros', members (Z), '1 2 4 8 9 13 15 16');
same ('generator', bits (g), '111010111');
same ('BCH, HT and Roos bounds, then the distance', [bounds(Z, 17), distance(g, 17)], '4 5 5 5');
same ('sums of {1, 2} and {0, 7, 14} modulo 17', unique (mod ([1; 2] + [0, 7, 14], 17))(:)', '1 2 8 9 15 16');
[A, S] = ndgrid (0:16, 1:16);
run = @(t) Z(mod (A + t * S, 17) + 1);
[a, s] = find (run (0) & run (1) & run (2));
same ('first three zeros in progression, as start and step', [a(1) - 1, s(1)], '13 3');
require ('no progression of four zeros', ! any ((run (0) & run (1) & run (2) & run (3))(:)));

section ('The (21,7) code');
Z = zset (21, [1, 3, 7, 9]);
g = generator (Z, 21);
same ('zeros', members (Z), '1 2 3 4 6 7 8 9 11 12 14 15 16 18');
same ('generator', bits (g), '100111011100011');
same ('4j + 3 modulo 21 for j = 0 to 6', mod (3 + 4 * (0:6), 21), '3 7 11 15 19 2 6');
require ('every a + b is a zero', all (Z(mod ([0; 1] + [3, 7, 11, 15, 2, 6], 21) + 1)(:)));
require ('20 is not a zero', ! Z(21));
same ('BCH, HT and Roos bounds, then the distance', [bounds(Z, 21), distance(g, 21)], '5 6 8 8');

section ('How often each bound is the distance');
stated = {7, '7 7 7 7'; 15, '31 29 31 31'; 17, '7 5 7 7'; 21, '63 51 53 57'; 23, '7 3 3 3'; 31, '127 93 96 96'};
for row = 1:rows (stated)
  n = stated{row, 1};
  lead = cellfun (@(c) c(1), cosets (n));
  hits = [0, 0, 0];
  total = 0;
  for pick = subsets (lead, numel (lead) - 1)
    Z = zset (n, pick{1});
    b = bounds (Z, n);
    d = distance (generator (Z, n), n);
    assert (all (diff ([b, d]) >= 0));
    hits = hits + (b == d);
    total++;
  end
  same (sprintf ('length %d: codes, then exact BCH, HT and Roos bounds', n), [total, hits], stated{row, 2});
end

section ('Idempotents');
found = zeros (1, 2);
sizes = [7, 15];
for i = 1:2
  n = sizes(i);
  c = 0:2 ^ n - 1;
  square = zeros (size (c));
  for j = 0:n - 1
    square = bitxor (square, bitand (floor (c / 2 ^ j), 1) * 2 ^ mod (2 * j, n));
  end
  found(i) = sum (square == c);
end
same ('idempotents among the 128 words of length 7', found(1), 8);
same ('idempotents among the 32768 words of length 15', found(2), 32);
parts = {};
for pick = subsets ([0, 1, 3], 3)
  c = word (members (zset (7, pick{1})));
  if (c)
    parts{end + 1} = [bits(c, 7), ':', bits(gcd2 (c, 129))];
  end
end
same ('idempotent and generator at length 7', strjoin (parts, ' '), ...
      '0000001:1 0010110:1011 1101000:1101 0010111:10111 1101001:11101 1111110:11 1111111:1111111');
e1 = idempotent (generator (zset (15, 1), 15), 15);
same ('idempotent of the (15,11) Hamming code', support (e1), '0 1 2 3 4 6 8 9 12');
e = word ([3, 6, 9, 12]);
same ('zeros and generator of x^3 + x^6 + x^9 + x^12', [jn(members (zerosof (e, 15))), ' ', bits(gcd2 (e, 2 ^ 15 + 1))], ...
      '0 5 10 1001');
e = word ([5, 10]);
same ('zeros and generator of x^5 + x^10', [jn(members (zerosof (e, 15))), ' ', bits(gcd2 (e, 2 ^ 15 + 1))], ...
      '0 3 6 9 12 100001');

section ('Quadratic-residue codes');
same ('squares modulo 7, 17 and 23', [jn(squares (7)), ' | ', jn(squares (17)), ' | ', jn(squares (23))], ...
      '1 2 4 | 1 2 4 8 9 13 15 16 | 1 2 3 4 6 8 9 12 13 16 18');
p = primes (999)(2:end);
good = p(arrayfun (@(q) any (squares (q) == 2), p));
require ('below 1000, 2 is a square modulo p exactly when p is 1 or 7 modulo 8', ...
         isequal (good, p(mod (p, 8) == 1 | mod (p, 8) == 7)));
same ('the first of them', good(1:8), '7 17 23 31 41 47 71 73');
same ('generators for 7, 17 and 23', [bits(residue_generator (7)), ' ', bits(residue_generator (17)), ' ', ...
                                      bits(residue_generator (23))], '1011 111010111 101011100011');
stated = {7, '4 3 3'; 17, '9 5 5'; 23, '12 7 7'; 31, '16 7 7'; 41, '21 7 9'; 47, '24 9 11'};
for row = 1:rows (stated)
  p = stated{row, 1};
  g = residue_generator (p);
  [low, odd] = even_and_odd (g, p);
  same (sprintf ('length %d: dimension, square-root bound, distance', p), ...
        [p - degree(g), root_bound(p, mod (p, 4) == 3), min(low, odd)], stated{row, 2});
  assert (odd < low);
end
d = 0:22;
same ('least d with d^2 - d + 1 >= 23 and least odd one', [d(find (d .^ 2 - d + 1 >= 23, 1)), root_bound(23, true)], '6 7');
b = [];
for p = [7, 17, 23, 31, 41, 47]
  Z = false (1, p);
  Z(squares (p) + 1) = true;
  b(end + 1) = bounds (Z, p)(1);
end
same ('BCH bounds for the same six lengths', b, '3 4 5 5 6 5');
g23 = residue_generator (23);
same ('weights of the length-23 code with nonzero counts', counted (weights (g23, 23)), ...
      '0:1 7:253 8:506 11:1288 12:1288 15:506 16:253 23:1');

section ('Back to the squares modulo 11');
two = [1];
for i = 1:10
  two(end + 1) = mod (2 * two(end), 23);
end
info = [two(mod (6 - (0:10), 11) + 1), 0];
check = [23 - two, 23];
same ('message positions', info, '18 9 16 8 4 2 1 12 6 3 13 0');
same ('check positions', check, '22 21 19 15 7 14 5 10 20 17 11 23');
R = zeros (12, 24);
for i = 1:12
  R(i, i + support (g23)) = 1;
  R(i, 24) = mod (numel (support (g23)), 2);
end
R = reduce_on (R, info)(:, check + 1);
same ('first row of the check part', char (R(1, :) + '0'), '110111000101');
B = zeros (12);
B(1:11, 1:11) = ismember (mod ((0:10)' + (0:10), 11), [0, squares(11)]);
B(1:11, 12) = 1;
B(12, 1:11) = 1;
require ('the check part is the matrix B of the Golay chapter', isequal (R, B));

section ('Duadic codes');
F = splittings (31);
same ('splittings of 31', splitting_text (F), '1 3 5 | 1 3 11 | 1 5 7 | 1 7 11');
require ('-1 gives every one of them', all (cellfun (@(a) any (a == 30), F(:, 2))));
d = b = [];
for i = 1:rows (F)
  Z = zset (31, F{i, 1});
  d(end + 1) = distance (generator (Z, 31), 31);
  b(end + 1) = bounds (Z, 31)(3);
end
same ('their distances', d, '7 7 7 7');
same ('Roos bounds for the four', b, '7 7 6 7');
have = [];
for n = 3:2:79
  if (! isempty (splittings (n)))
    have(end + 1) = n;
  end
end
same ('lengths below 80 with a splitting', have, '7 17 23 31 41 47 49 71 73 79');
square = [];
for n = 3:2:199
  if (any (mod ((0:n - 1) .^ 2, n) == 2))
    square(end + 1) = n;
  end
end
same ('lengths below 200 modulo which 2 is a square', square, ...
      '7 17 23 31 41 47 49 71 73 79 89 97 103 113 119 127 137 151 161 167 191 193 199');
C = cosets (49);
same ('cosets modulo 49, by leader and size', strtrim (sprintf ('%d:%d ', [cellfun(@(c) c(1), C); cellfun(@numel, C)])), ...
      '0:1 1:21 3:21 7:3 21:3');
same ('splittings of 49', splitting_text (splittings (49)), '1 7 | 1 21');
f1 = word ([21, 7, 0]);
f3 = word ([21, 14, 0]);
require ('x^49 + 1 is the product of x + 1, 1011, 1101, f1 and f3', ...
         clmul (clmul (f1, f3), clmul (3, clmul (11, 13))) == 2 ^ 49 + 1);
names = {'x^3 + x + 1', 11; 'x^3 + x^2 + 1', 13};
for i = 1:2
  g = clmul (f1, names{i, 2});
  [low, odd] = even_and_odd (g, 49);
  same (sprintf ('(49,%d) code with %s: least even and odd weight', 49 - degree (g), names{i, 1}), [low, odd], '4 9');
end
require ('1 + x^14 + x^21 + x^28 is in the first of them', divide (word ([0, 14, 21, 28]), clmul (f1, 11)) == 0);
same ('square-root bound for 49 with -1', root_bound (49, true), 9);

section ('Maximal-length and simplex codes');
left = @(n, i) mod (-members (zset (n, i)), n);
Z = true (1, 15);
Z(left (15, 1) + 1) = false;
g = generator (Z, 15);
same ('zeros of the dual of the (15,11) Hamming code', members (Z), '0 1 2 3 4 5 6 8 9 10 12');
same ('generator', bits (g), '111101011001');
same ('weights with nonzero counts', counted (weights (g, 15)), '0:1 8:15');
t = trace_word (15);
same ('trace word, its support, its weight', sprintf ('%s | %s | %d', bits (t, 15), jn (support (t)), popcount (t)), ...
      '111101011001000 | 3 6 7 9 11 12 13 14 | 8');
require ('the trace word is an idempotent with those zeros', times (t, t, 15) == t && isequal (zerosof (t, 15), Z));
r = rotations (t, 15);
require ('its 15 rotations are the 15 nonzero codewords', ...
         numel (unique (r)) == 15 && all (arrayfun (@(c) divide (c, g) == 0, r)));
same ('bounds for that zero set', bounds (Z, 15), '8 8 8');
stated = {3, 7, '3 3 0 4'; 5, 31, '5 15 0 16'};
for row = 1:2
  n = stated{row, 2};
  Z = true (1, n);
  Z(left (n, 1) + 1) = false;
  g = generator (Z, n);
  same (sprintf ('m = %d: dimension, consecutive zeros from 0, weights present', stated{row, 1}), ...
        [n - degree(g), find(! Z, 1) - 1, find(weights (g, n)) - 1], stated{row, 3});
end
g = generator (! zset (15, 3), 15);
same ('only C3 left out of the zeros: generator and weights', [bits(g), ' ', counted(weights (g, 15))], ...
      '110001100011 0:1 6:10 12:5');

section ('Exercises');
e2 = idempotent (generator (zset (15, 3), 15), 15);
meet = times (e1, e2, 15);
require ('e1 e2 has the zeros C1 and C3', isequal (zerosof (meet, 15), zset (15, [1, 3])));
require ('e1 + e2 + e1 e2 has the zeros common to both', ! any (zerosof (bitxor (bitxor (e1, e2), meet), 15)));
same ('square-root bounds for 71, 73 and 79', [root_bound(71, true), root_bound(73, false), root_bound(79, true)], '9 9 11');
Z = zset (17, [0, 1]);
same ('(17,8) code with zeros C0 and C1: BCH bound and distance', [bounds(Z, 17)(1), distance(generator (Z, 17), 17)], '6 6');
same ('number of cosets modulo 31 and of idempotents', [numel(cosets (31)), 2 ^ numel(cosets (31))], '7 128');
same ('squares modulo 15', unique (mod ((0:14) .^ 2, 15)), '0 1 4 6 9 10');
Z = zset (31, [1, 3, 5]);
same ('(31,16) code with zeros C1, C3, C5: bounds and distance', [bounds(Z, 31), distance(generator (Z, 31), 31)], '7 7 7 7');

printf ('\nAll chapter 50 numbers reproduced.\n');
