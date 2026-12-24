% Reproduce the numbers in chapter 64 of Error Correction Coding,
% "Reed-Solomon Codes", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch64_reed_solomon_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch64_reed_solomon_codes.py and prints the same
% lines, which tools/compare-routes.sh checks. Field elements of GF(16) are
% printed as exponents of alpha, with "zero" for the element 0. A polynomial or a
% word is a row with the constant term first, and a list of them is a matrix with
% one row each. The Python route calls the decoder of chapter 63 for the burst
% example, and this one solves the two equations for the error locator directly.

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

function section (title)
  printf ('\n%s\n', title);
end

% The field GF(2^m): ex(i + 1) is alpha^i and lg(v + 1) is the exponent of v.
% With no arguments it is GF(16), and the tables are built once for each field.

function [ex, lg] = field (m)
  persistent E L;
  if (isempty (E))
    E = cell (1, 8);
    L = cell (1, 8);
  end
  if (isempty (E{m}))
    if (m == 4)
      reduce = 19;
    else
      reduce = 285;
    end
    order = 2 ^ m - 1;
    e = zeros (1, order);
    l = zeros (1, order + 1);
    x = 1;
    for i = 0:order - 1
      e(i + 1) = x;
      l(x + 1) = i;
      x = 2 * x;
      if (x > order)
        x = bitxor (x, reduce);
      end
    end
    E{m} = e;
    L{m} = l;
  end
  ex = E{m};
  lg = L{m};
end

function r = mul (a, b, m = 4)
  [ex, lg] = field (m);
  r = ex(mod (lg(a + 1) + lg(b + 1), 2 ^ m - 1) + 1);
  r = reshape (r, size (a + b)) .* (a != 0) .* (b != 0);
end

function r = at (j)
  r = field (4)(mod (j, 15) + 1);
end

function r = inverse (a)
  [~, lg] = field (4);
  r = at (15 - lg(a + 1));
end

function s = names (v)
  [~, lg] = field (4);
  c = cell (1, numel (v));
  for i = 1:numel (v)
    if (v(i) == 0)
      c{i} = 'zero';
    else
      c{i} = sprintf ('%d', lg(v(i) + 1));
    end
  end
  s = strjoin (c, ' ');
end

% The values of every row of p at every point, one row of values for each row.

function out = values (p, points)
  out = zeros (rows (p), numel (points));
  for i = 1:numel (points)
    y = zeros (rows (p), 1);
    for j = columns (p):-1:1
      y = bitxor (mul (y, points(i)), p(:, j));
    end
    out(:, i) = y;
  end
end

% The products of every row of p with one polynomial g.

function out = times_ (p, g)
  out = zeros (rows (p), columns (p) + numel (g) - 1);
  for j = 1:numel (g)
    at_ = j:j + columns (p) - 1;
    out(:, at_) = bitxor (out(:, at_), mul (p, g(j)));
  end
end

function g = generator (roots_)
  g = 1;
  for z = roots_
    g = times_ (g, [z, 1]);
  end
end

% Division of every row of p by a monic g.

function [q, r] = divide (p, g)
  d = numel (g) - 1;
  q = zeros (rows (p), columns (p) - d);
  for top = columns (p):-1:d + 1
    c = p(:, top);
    q(:, top - d) = c;
    for i = 1:d + 1
      p(:, top - d - 1 + i) = bitxor (p(:, top - d - 1 + i), mul (c, g(i)));
    end
  end
  r = p(:, 1:d);
end

% For every row of given values, the polynomial of least degree through them.

function out = interpolate (points, given)
  out = zeros (rows (given), numel (points));
  for i = 1:numel (points)
    basis = generator (points([1:i - 1, i + 1:end]));
    c = mul (given(:, i), inverse (values (basis, points(i))));
    for j = 1:numel (points)
      out(:, j) = bitxor (out(:, j), mul (c, basis(j)));
    end
  end
end

function out = at7 (p, points)
  out = zeros (rows (p), numel (points));
  for j = columns (p):-1:1
    out = mod (out .* points + p(:, j), 7);
  end
end

% All rows of k symbols from 0 to q - 1, the first symbol changing slowest.

function out = every (q, k)
  n = (0:q ^ k - 1)';
  out = zeros (q ^ k, k);
  for j = 1:k
    out(:, j) = mod (floor (n / q ^ (k - j)), q);
  end
end

function out = weights (words)
  w = sum (words != 0, 2);
  out = zeros (1, columns (words) + 1);
  for i = 0:columns (words)
    out(i + 1) = sum (w == i);
  end
end

function out = formula (n, k, q)
  d = n - k + 1;
  out = [1, zeros(1, n)];
  for w = d:n
    s = 0;
    for j = 0:w - d
      s += (-1) ^ j * nchoosek (w, j) * (q ^ (w - d + 1 - j) - 1);
    end
    out(w + 1) = nchoosek (n, w) * s;
  end
end

function ok = any_k_fix (words, k)
  ok = true;
  for p = nchoosek (1:columns (words), k)'
    ok = ok && rows (unique (words(:, p), 'rows')) == rows (words);
  end
end

function ok = same_set (a, b)
  ok = isequal (unique (a, 'rows'), unique (b, 'rows'));
end

function n = touched (start, len, m)
  n = numel (unique (floor ((start:start + len - 1) / m)));
end

function n = worst (len, m)
  n = 0;
  for s = 0:m - 1
    n = max (n, touched (s, len, m));
  end
end

function best = sure (t, m)
  best = 0;
  for b = 1:t * m
    if (worst (b, m) <= t)
      best = b;
    end
  end
end

function n = coset_checks (t)
  all_ = [];
  for j = 1:2 * t
    all_ = [all_, mod(j * 2 .^ (0:5), 63)];
  end
  n = numel (unique (all_));
end

function s = beyond (n, t, p)
  s = 0;
  for i = t + 1:n
    s += bincoeff (n, i) * p ^ i * (1 - p) ^ (n - i);
  end
end

function out = checks (data, g)
  register = zeros (1, 16);
  for d = data
    c = bitxor (d, register(end));
    register = bitxor ([0, register(1:end - 1)], mul (c, g(1:16), 8));
  end
  out = fliplr (register);
end

beta_ = at (3 * (0:4));
message = [at(1), at(0), at(2)];
small_g = [at(9), at(2), at(0)];

printf ('  %-66s %-16s chapter\n', 'quantity', 'computed');

section ('Three numbers and six values, modulo 7');
same ('values of 2 + 3x + x^2 at 1, 2, ..., 6', at7 ([2, 3, 1], 1:6), '6 5 6 2 0 0');
all3 = every (7, 3);
fits = all3(all (at7 (all3, [1, 5, 6]) == [6, 0, 0], 2), :);
same ('polynomials of degree below 3 with values 6, 0, 0 at 1, 5, 6', rows (fits), 1);
same ('that polynomial', fits, '2 3 1');
words = at7 (all3, 1:6);
same ('number of words of each weight, 0 to 6', weights (words), '1 0 0 0 90 108 144');
same ('the same from the formula', formula (6, 3, 7), '1 0 0 0 90 108 144');
require ('any three values fix the word', any_k_fix (words, 3));
order = mod (3 .^ (0:5), 7);
same ('powers of 3 modulo 7', order, '1 3 2 6 4 5');
turned = at7 ([2, 3, 1], order);
same ('the values in that order', turned, '6 6 5 0 2 0');
same ('that word as a polynomial at 1, 3, 3^2, ..., 3^5', at7 (turned, order), '5 0 0 0 6 4');
same ('six times the coefficients 2, 0, 0, 0, 1, 3 modulo 7', mod (6 * [2, 0, 0, 0, 1, 3], 7), '5 0 0 0 6 4');

section ('One message and four encoders, length 5 over GF(16)');
same ('generator polynomial with zeros beta and beta^2', names (generator (beta_(2:3))), names (small_g));
same ('evaluation encoder', names (values (message, beta_)), '10 12 10 11 4');
same ('multiplication by g(x)', names (times_ (message, small_g)), '10 1 3 1 2');
[quotient, rest] = divide ([0, 0, message], small_g);
same ('quotient of x^2 m(x) by g(x)', names (quotient), '2 1 2');
same ('remainder', names (rest), '11 2');
same ('systematic word by division', names ([rest, message]), '11 2 1 0 2');
through = interpolate (beta_(3:5), message);
same ('polynomial through the message at beta^2, beta^3, beta^4', names (through), '13 9 14');
same ('systematic word by evaluation', names (values (through, beta_)), '11 2 1 0 2');
messages = every (16, 3);
by_value = values (messages, beta_);
by_product = times_ (messages, small_g);
[~, rest] = divide ([zeros(4096, 2), messages], small_g);
by_division = [rest, messages];
by_points = values (interpolate (beta_(3:5), messages), beta_);
same ('number of codewords', rows (unique (by_value, 'rows')), 4096);
require ('the four encoders give the same set of words', same_set (by_value, by_product)
         && same_set (by_value, by_division) && same_set (by_value, by_points));
require ('the two systematic encoders agree on every message', isequal (by_division, by_points));
same ('messages on which evaluation and multiplication agree', sum (all (by_value == by_product, 2)), 1);

section ('Which zeros go with which points');
same ('evaluation word at beta^0, beta^1, ..., beta^4', names (values (values (message, beta_), beta_)), '1 zero zero 2 0');
turned = mul (at (2 * (0:14)), values (at (0:8), at (0:14)));
j = -7:7;
same ('length 15, k = 9, multipliers alpha^(2i): zeros at exponents', j(values (turned, at (j)) == 0), '-1 0 1 2 3 4');
good = true;
for b = 0:14
  for k = 1:14
    f = at (5 * (0:k - 1) + b);
    word = mul (at ((0:14) * (1 - b)), values (f, at (0:14)));
    held = find (values (word, at (0:14)) == 0) - 1;
    good = good && isequal (held, sort (mod (b + (0:14 - k), 15)));
  end
end
require ('length 15: multipliers alpha^(i(1-b)) give the zeros from b on', good);
same ('generator polynomial with zeros alpha to alpha^4', names (generator (at (1:4))), '10 3 6 13 0');

section ('Any k symbols, the dual and the weights');
require ('any three of the five symbols fix the codeword', any_k_fix (by_value, 3));
same ('number of words of each weight, 0 to 5', weights (by_value), '1 0 0 150 975 2970');
same ('the same from the formula', formula (5, 3, 16), '1 0 0 150 975 2970');
dual = values (every (16, 2), beta_);
for i = 1:5
  dual(:, i) = mul (dual(:, i), beta_(i));
end
good = true;
for i = 0:2
  row = at (3 * i * (0:4));
  total = zeros (256, 1);
  for j = 1:5
    total = bitxor (total, mul (dual(:, j), row(j)));
  end
  good = good && all (total == 0);
end
require ('the 256 words with multipliers beta^i are orthogonal to the code', good);
require ('their zeros are 1, beta and beta^2', all (all (values (dual, beta_(1:3)) == 0)));
same ('weights of the dual, 0 to 5', weights (dual), '1 0 0 0 75 180');
same ('codewords of weight 5 in the (15,11) code, by the formula', formula (15, 11, 16)(6), 45045);
require ('the formula adds up to 16^11', sum (formula (15, 11, 16)) == 16 ^ 11);
longer = [at7(all3, 0:6), all3(:, 3)];
same ('length 8 modulo 7, weights 0 to 8', weights (longer), formula (8, 3, 7));
same ('smallest nonzero weight there', find (weights (longer)(2:end), 1), 6);

section ('Bursts of bits in m-bit symbols');
stated = {'1 2 2 2', '2 2 2 2', '2 2 2 3'};
for len = 4:6
  same (sprintf ('4-bit symbols touched by %d bits, by starting bit 0 to 3', len),
        arrayfun (@(s) touched (s, len, 4), 0:3), stated{len - 3});
end
good = true;
for m = 1:10
  for b = 1:100
    good = good && worst (b, m) == 1 + ceil ((b - 1) / m);
  end
end
require ('worst case is 1 + ceiling((B-1)/m), for m to 10 and B to 100', good);
same ('longest burst always inside t = 2 symbols of 4 bits', sure (2, 4), 5);
same ('longest burst always inside t = 8 symbols of 8 bits', sure (8, 8), 57);
same ('longest burst always inside t = 16 symbols of 8 bits', sure (16, 8), 121);
same ('longest burst always inside 80 symbols of 8 bits', sure (80, 8), 633);
word = values ([1, 0, 0, at(1)], at (0:14));
same ('values of 1 + alpha x^3 at the 15 powers of alpha', names (word), '4 1 9 5 6 4 1 9 5 6 4 1 9 5 6');
errors = zeros (1, 15);
errors(8:9) = [at(0), at(12)];
received = bitxor (word, errors);
same ('received symbols at positions 7 and 8', names (received(8:9)), '7 14');
S = values (received, at (1:4));
same ('syndromes S_1 to S_4', names (S), '13 2 zero 2');
require ('the same syndromes from the errors alone', isequal (S, values (errors, at (1:4))));
D = inverse (bitxor (mul (S(2), S(2)), mul (S(1), S(3))));
L1 = mul (D, bitxor (mul (S(3), S(2)), mul (S(1), S(4))));
L2 = mul (D, bitxor (mul (S(2), S(4)), mul (S(3), S(3))));
found = find (values ([1, L1, L2], at (-(0:14))) == 0) - 1;
same ('positions found by the decoder', found, '7 8');
X = at (found);
Y2 = mul (bitxor (S(2), mul (X(1), S(1))), inverse (mul (X(2), bitxor (X(1), X(2)))));
Y1 = mul (bitxor (S(1), mul (Y2, X(2))), inverse (X(1)));
same ('values found by the decoder', names ([Y1, Y2]), '0 12');

section ('Scattered bits: 60 bits as 15 symbols or as one binary word');
same ('check bits of the length-63 BCH codes for t = 2 and t = 3', [coset_checks(2), coset_checks(3)], '12 18');
same ('patterns of one or two symbol errors', 15 * 15 + nchoosek (15, 2) * 15 ^ 2, 23850);
same ('patterns of one or two bit errors in 60 bits', 60 + nchoosek (60, 2), 1830);
triples = floor (nchoosek (0:59, 3) / 4);
spread = sum (triples(:, 1) != triples(:, 2) & triples(:, 2) != triples(:, 3));
same ('patterns of three wrong bits', rows (triples), 34220);
same ('of these, patterns that touch three symbols', spread, 29120);
same ('percentage that touch at most two symbols', sprintf ('%.1f', 100 * (34220 - spread) / 34220), '14.9');
word = [1, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0];
require ('the word 100010111 has the zeros alpha to alpha^4', all (values (word, at (1:4)) == 0));
chances = [0.01, 0.001];
shown = {'0.01', '0.001'};
stated = {'1.95e-02 2.24e-02 3.12e-03', '2.80e-05 3.28e-05 4.66e-07'};
for i = 1:2
  p = chances(i);
  row = [beyond(15, 2, 1 - (1 - p) ^ 4), beyond(60, 2, p), beyond(60, 3, p)];
  same (sprintf ('more errors than allowed at p = %s: RS, BCH t = 2, BCH t = 3', shown{i}),
        strtrim (sprintf ('%.2e ', row)), stated{i});
end

section ('Shortened codes');
short = by_value(by_value(:, 5) == 0, 1:4);
same ('words of the length-5 code with last symbol zero', rows (short), 256);
same ('weights of the (4,2) code, 0 to 4', weights (short), '1 0 0 60 195');
same ('the same from the formula', formula (4, 2, 16), '1 0 0 60 195');
scaled = values (every (16, 2), beta_(1:4));
for i = 1:4
  scaled(:, i) = mul (scaled(:, i), bitxor (beta_(i), beta_(5)));
end
require ('they are values of degree below 2 with multipliers', same_set (scaled, short));
same ('the rotated word 1, 0, alpha^9, alpha^2 at beta', names (values ([1, 0, at(9), at(2)], beta_(2))), '11');
power = field (8);
g = 1;
for j = 0:15
  g = bitxor ([0, g], [mul(g, power(j + 1), 8), 0]);
end
data = [71, mod(37 * (1:187) + 11, 256)];
word = [data, checks(data, g)];
same ('bytes in the shortened word', numel (word), 204);
if (isequal (checks (data, g), checks ([zeros(1, 51), data], g)))
  agree = 'True';
else
  agree = 'False';
end
same ('check bytes of 188 bytes, and of 51 zero bytes and the 188', agree, 'True');
wrong = 0;
for j = 0:15
  s = 0;
  for c = word
    s = bitxor (mul (s, power(j + 1), 8), c);
  end
  wrong += s != 0;
end
same ('nonzero syndromes at exponents 0 to 15', wrong, 0);
same ('check bytes as a percentage of 255 and of 204', sprintf ('%.1f %.1f', 1600 / 255, 1600 / 204), '6.3 7.8');

section ('Exercises');
fits = all3(all (at7 (all3, 1:3) == [3, 2, 5], 2), :);
same ('values 3, 2, 5 at 1, 2, 3 modulo 7', fits, '1 0 2');
same ('the other three values', at7 ([1, 0, 2], 4:6), '5 2 3');
[~, rest] = divide ([0, 0, 0, 0, 1], small_g);
same ('remainder of x^4 by g(x)', names (rest), '8 6');
same ('check bytes as a percentage of 255 and of 132', sprintf ('%.1f %.1f', 3200 / 255, 3200 / 132), '12.5 24.2');
same ('weights of the (4,2) code over 7 elements', formula (4, 2, 7), '1 0 0 24 24');

printf ('\nAll chapter 64 numbers reproduced.\n');
