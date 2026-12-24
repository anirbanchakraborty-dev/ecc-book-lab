% Reproduce the numbers in chapter 66 of Error Correction Coding,
% "Reed-Solomon Encoder and Syndrome Architectures", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch66_rs_encoder_and_syndrome_architectures.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch66_rs_encoder_and_syndrome_architectures.py and
% prints the same lines, which tools/compare-routes.sh checks. Elements of GF(16) are
% printed as exponents of alpha, with "zero" for the element 0. A register or a
% polynomial is a row with the constant term first. The gate count follows the rules
% stated in the Python route: a row of w ones in a multiplier's matrix costs w - 1
% two-input XOR gates, each row is counted alone, the constants 0 and 1 cost nothing,
% and an adder of two symbols of m bits costs m gates even where one of its inputs
% comes from the constant 0.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
  elseif (isempty (v))
    s = 'none';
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

% The field in use. EX(i + 1) is alpha^i, LG(v + 1) is the exponent of v, and row
% v of ONES holds the number of ones in each row of the matrix of the constant v.

function use_field (m, modulus)
  global M Q EX LG ONES
  M = m;
  Q = 2 ^ m;
  EX = zeros (1, Q - 1);
  LG = zeros (1, Q);
  x = 1;
  for i = 0:Q - 2
    EX(i + 1) = x;
    LG(x + 1) = i;
    x = 2 * x;
    if (x >= Q)
      x = bitxor (x, modulus);
    end
  end
  ONES = zeros (Q - 1, m);
  for i = 0:m - 1
    column = mul (1:Q - 1, 2 ^ i);
    for b = 0:m - 1
      ONES(:, b + 1) += bitget (column, b + 1)';
    end
  end
end

function r = a_to (i)
  global Q EX
  r = EX(mod (i, Q - 1) + 1);
end

function r = mul (a, b)
  global Q EX LG
  r = EX(mod (LG(a + 1) + LG(b + 1), Q - 1) + 1) .* (a != 0) .* (b != 0);
end

function r = inv_of (a)
  global LG
  r = a_to (-LG(a + 1));
end

function s = names (v)
  global LG
  parts = cell (1, numel (v));
  for i = 1:numel (v)
    if (v(i) == 0)
      parts{i} = 'zero';
    else
      parts{i} = sprintf ('%d', LG(v(i) + 1));
    end
  end
  s = strjoin (parts, ' ');
end

% XOR gates of the multipliers by the constants in v, each counted where it stands.

function n = cost (v)
  global ONES M
  v = v(v != 0);
  n = sum (sum (ONES(v(:), :))) - M * numel (v);
end

function n = levels (signals)
  n = 0;
  while (2 ^ n < signals)
    n++;
  end
end

function g = generator (zs)
  g = 1;
  for z = zs
    g = bitxor ([0, g], [mul(g, z), 0]);
  end
end

function v = value_at (poly, z)
  v = 0;
  for c = fliplr (poly)
    v = bitxor (mul (v, z), c);
  end
end

function v = values_at (poly, zs)
  v = arrayfun (@(z) value_at (poly, z), zs);
end

function [f, s] = clock_once (g, s, m)
  f = bitxor (m, s(end));
  s = bitxor ([0, s(1:end - 1)], mul (g(1:end - 1), f));
end

% One row per symbol: the feedback symbol, then the contents of the register.

function rows = encode (g, symbols)
  s = zeros (1, numel (g) - 1);
  rows = zeros (numel (symbols), numel (g));
  for i = 1:numel (symbols)
    [f, s] = clock_once (g, s, symbols(i));
    rows(i, :) = [f, s];
  end
end

% Row i holds x^(r + i - 1) modulo g.

function cols = columns_of (g, p)
  cols = zeros (p, numel (g) - 1);
  c = g(1:end - 1);
  for i = 1:p
    cols(i, :) = c;
    [~, c] = clock_once (g, c, 0);
  end
end

function [f, new] = wide_clock (cols, s, word)
  p = rows (cols);
  r = numel (s);
  f = fliplr (word);
  k = (1:p) + r - p;
  f(k >= 1) = bitxor (f(k >= 1), s(k(k >= 1)));
  new = zeros (1, r);
  if (p < r)
    new(p + 1:r) = s(1:r - p);
  end
  for i = 1:p
    new = bitxor (new, mul (cols(i, :), f(i)));
  end
end

function w = words_of (symbols, p)
  full = [zeros(1, mod (-numel (symbols), p)), symbols];
  w = reshape (full, p, [])';
end

function out = wide_encode (g, symbols, p)
  cols = columns_of (g, p);
  w = words_of (symbols, p);
  s = zeros (1, numel (g) - 1);
  out = zeros (rows (w), p + numel (s));
  for i = 1:rows (w)
    [f, s] = wide_clock (cols, s, w(i, :));
    out(i, :) = [f, s];
  end
end

function basis = lagrange (zs)
  g = generator (zs);
  r = numel (zs);
  basis = zeros (r, r);
  for j = 1:r
    q = zeros (1, r);
    c = 0;
    for i = r:-1:1
      c = bitxor (mul (c, zs(j)), g(i + 1));
      q(i) = c;
    end
    basis(j, :) = mul (q, inv_of (value_at (q, zs(j))));
  end
end

function out = cells_after (zs, symbols, p = 1)
  w = words_of (symbols, p);
  s = zeros (1, numel (zs));
  out = zeros (rows (w), numel (zs));
  for i = 1:rows (w)
    t = zeros (1, numel (zs));
    power = ones (1, numel (zs));
    for k = p:-1:1
      t = bitxor (t, mul (power, w(i, k)));
      power = mul (power, zs);
    end
    s = bitxor (mul (s, power), t);
    out(i, :) = s;
  end
end

function out = from_values (basis, values)
  out = zeros (1, numel (values));
  for j = 1:numel (values)
    out = bitxor (out, mul (basis(j, :), values(j)));
  end
end

function n = distinct_cost (g)
  n = cost (unique (g(1:end - 1)));
end

function yes = palindrome (g)
  yes = isequal (g, fliplr (g));
end

% The most ones that one bit of one register sums, over the constants in cols, with
% one more for the register p places below where there is one.

function n = heaviest (cols, p)
  global ONES M
  n = 0;
  for i = 1:columns (cols)
    c = cols(:, i);
    c = c(c != 0);
    n = max (n, max (sum (ONES(c, :), 1)) + (i - 1 >= p));
  end
end

function c = link_costs (widths)
  global ONES M
  r = 30;
  zs = a_to (0:r - 1);
  g = generator (zs);
  basis = lagrange (zs);
  c.matrix = cost (basis);
  c.matrix_adders = r * (r - 1) * M;
  shifted = zeros (r, r);
  for j = 1:r
    shifted(j, :) = mul (basis(j, :), a_to ((j - 1) * r));
  end
  c.shifted = cost (shifted);
  single = max (max (ONES(zs, :)));
  for w = 1:numel (widths)
    p = widths(w);
    cols = columns_of (g, p);
    q = min (p, r);
    last = cols(p - q + 1:p, :);
    c.direct(w) = cost (cols) + r * p * M;
    c.direct_levels(w) = 1 + levels (heaviest (cols, p));
    c.split(w) = cost (cols) + cost (last) + M * (r * (p - 1) + r * q + max (r - p, 0));
    c.split_levels(w) = levels (heaviest (last, p) + 1);
    c.flat(w) = cost (a_to ((0:r - 1)' * (1:p))) + r * p * M;
    c.flat_levels(w) = levels (max (max (ONES(a_to ((0:r - 1) * p), :))) + 1);
    c.chain(w) = p * cost (zs) + r * p * M;
    c.chain_levels(w) = p * levels (single + 1);
    c.values(w) = c.flat(w) + c.matrix + c.matrix_adders;
  end
end

% The checks.

function check_serial ()
  section ('The serial encoder over GF(16)');
  zs = a_to (1:4);
  message = a_to ([0, 2, 5]);
  g = generator (zs);
  same ('g(x), constant term first', names (g), '10 3 6 13 0');
  t = encode (g, message);
  same ('feedback symbols', names (t(:, 1)'), '0 14 8');
  stated = {'10 3 6 13', '9 4 11 4', '3 2 9 1'};
  for i = 1:3
    same ('register after the next symbol', names (t(i, 2:5)), stated{i});
  end
  word = [message, fliplr(t(3, 2:5))];
  same ('codeword in the order sent', names (word), '0 2 5 1 9 2 3');
  same ('its values at the four zeros', names (values_at (fliplr (word), zs)), 'zero zero zero zero');
  each = arrayfun (@(v) cost (v), g(1:4));
  same ('XOR gates of the products by g0 g1 g2 g3', each, '9 3 5 3');
  same ('XOR gates of the four products and four adders', sum (each) + 16, 36);
end

function check_palindromes ()
  section ('The first exponent of the generator');
  stated = {'6 0 4 12 0', '10 3 6 13 0', '14 6 8 14 0', '3 9 10 0 0', '7 12 12 1 0', '11 0 14 2 0', ...
            '0 3 1 3 0', '4 6 3 4 0', '8 9 5 5 0', '12 12 7 6 0', '1 0 9 7 0', '5 3 11 8 0', ...
            '9 6 13 9 0', '13 9 0 10 0', '2 12 2 11 0'};
  costs = [16, 20, 12, 20, 13, 11, 4, 13, 19, 17, 15, 22, 16, 20, 16];
  for b = 0:14
    g = generator (a_to (b + (0:3)));
    same (sprintf ('b = %d, g(x)', b), names (g), stated{b + 1});
    same (sprintf ('b = %d, XOR gates of the distinct products', b), distinct_cost (g), costs(b + 1));
  end
  good = true;
  for r = 1:14
    for b = 0:14
      good = good && palindrome (generator (a_to (b + (0:r - 1)))) == (mod (2 * b + r - 1, 15) == 0);
    end
  end
  require ('n = 15: g is its own reversal exactly when 15 divides 2b + r - 1', good);
  use_field (8, 391);
  cases = [32, 112, 15, 30, 316, 690, 599; 16, 120, 8, 15, 213, 346, 281];
  for k = 1:2
    r = cases(k, 1);
    b = cases(k, 2);
    counts = zeros (1, 255);
    others = zeros (1, 255);
    yes = false (1, 255);
    for c = 0:254
      g = generator (a_to (11 * (c + (0:r - 1))));
      counts(c + 1) = distinct_cost (g);
      others(c + 1) = numel (setdiff (g(1:end - 1), 1));
      yes(c + 1) = palindrome (g);
    end
    same (sprintf ('CCSDS field, r = %d: first exponents with a palindrome', r), find (yes) - 1, b);
    same (sprintf ('r = %d, b = %d: distinct constants other than 1', r, b), others(b + 1), cases(k, 3));
    same (sprintf ('r = %d, b = 1: distinct constants other than 1', r), others(2), cases(k, 4));
    same (sprintf ('r = %d, b = %d: XOR gates of the distinct products', r, b), counts(b + 1), cases(k, 5));
    same (sprintf ('r = %d, b = 1: XOR gates of the distinct products', r), counts(2), cases(k, 6));
    counts(b + 1) = Inf;
    same (sprintf ('r = %d: the smallest count for any other b', r), min (counts), cases(k, 7));
  end
end

function check_wide ()
  section ('Two symbols per clock');
  g = generator (a_to (1:4));
  cols = columns_of (g, 2);
  same ('x^4 modulo g', names (cols(1, :)), '10 3 6 13');
  same ('x^5 modulo g', names (cols(2, :)), '8 8 7 1');
  t = wide_encode (g, a_to ([0, 2, 5]), 2);
  same ('f0 and f1 at the first clock', names (t(1, 1:2)), '0 zero');
  same ('register after the first clock', names (t(1, 3:6)), '10 3 6 13');
  same ('f0 and f1 at the second clock', names (t(2, 1:2)), '9 14');
  same ('register after the second clock', names (t(2, 3:6)), '3 2 9 1');
  same ('XOR gates of the eight products', cost (cols), 39);
  same ('XOR gates with the adders', cost (cols) + 32, 71);
end

function check_values ()
  section ('The check symbols from values');
  zs = a_to (1:4);
  basis = lagrange (zs);
  stated = {'10 1 13 1', '2 5 8 9', '0 9 1 8', '4 11 9 13'};
  for j = 1:4
    same ('next L_j(x)', names (basis(j, :)), stated{j});
  end
  t = cells_after (zs, [a_to([0, 2, 5]), 0, 0, 0, 0]);
  same ('cells after the three message symbols', names (t(3, :)), '9 5 6 12');
  same ('cells after four zeros more', names (t(7, :)), '13 13 3 13');
  same ('check symbols c0 to c3', names (from_values (basis, t(7, :))), '3 2 9 1');
  g = generator (zs);
  good = true;
  for place = 1:11
    for bit = 0:3
      message = zeros (1, 11);
      message(place) = 2 ^ bit;
      want = encode (g, message)(end, 2:5);
      for p = 2:6
        good = good && isequal (wide_encode (g, message, p)(end, p + 1:p + 4), want);
      end
      good = good && isequal (from_values (basis, cells_after (zs, [message, 0, 0, 0, 0], 3)(end, :)), want);
    end
  end
  require ('three encoders agree on the 44 one-bit messages of length 11', good);
end

function check_syndromes ()
  section ('The syndrome cells');
  zs = a_to (1:4);
  received = a_to ([0, 1, 5, 1, 9, 2, 3]);
  stated = {'0 0 0 0', 'zero 5 9 0', '5 13 14 8', '11 4 5 13', '8 5 12 11', '11 12 8 8', '10 0 5 10'};
  t = cells_after (zs, received);
  for i = 1:7
    same (sprintf ('cells after the symbol %s', names (received(i))), names (t(i, :)), stated{i});
  end
  same ('5 + 5k modulo 15 for k = 1 to 4', mod (5 + 5 * (1:4), 15), '10 0 5 10');
  stated = {'0 0 0 0', '5 13 14 8', '8 5 12 11', '10 0 5 10'};
  t = cells_after (zs, received, 2);
  for i = 1:4
    same ('cells after the next word of two', names (t(i, :)), stated{i});
  end
  g = generator (zs);
  again = encode (g, received(1:3))(end, 2:5);
  same ('check symbols computed again, c0 to c3', names (again), '8 14 8 11');
  rest = bitxor (again, fliplr (received(4:7)));
  same ('sum with the received check symbols', names (rest), '13 13 12 6');
  same ('its values at the four zeros', names (values_at (rest, zs)), '10 0 5 10');
  whole = encode (g, received)(end, 2:5);
  same ('register after all seven symbols', names (whole), '3 14 4 3');
  same ('its values at the four zeros', names (values_at (whole, zs)), '14 8 2 11');
end

function check_link ()
  section ('The Ethernet codes');
  use_field (10, 1033);
  checks = fliplr (encode (generator (a_to (0:13)), 1023:-1:510)(end, 2:15));
  same ('RS(528,514), published example', checks, '451 952 674 140 539 287 460 438 559 883 542 885 930 191');
  widths = [1, 2, 4, 8, 16, 32];
  c = link_costs (widths);
  same ('products of the matrix L', c.matrix, 35584);
  same ('adders of the matrix L', c.matrix_adders, 8700);
  same ('matrix L with its adders', c.matrix + c.matrix_adders, 44284);
  same ('products with the powers of the zeros inside', c.shifted, 35370);
  show = {'direct', c.direct, [1460, 2968, 5944, 11636, 23868, 48508]; ...
          'direct levels', c.direct_levels, [5, 6, 6, 7, 8, 9]; ...
          'split', c.split, [2910, 5916, 11848, 23192, 47576, 93748]; ...
          'split levels', c.split_levels, [4, 5, 5, 6, 7, 8]; ...
          'values', c.values, [45028, 46080, 48406, 53636, 64580, 87473]; ...
          'flat', c.flat, [744, 1796, 4122, 9352, 20296, 43189]; ...
          'flat levels', c.flat_levels, [3, 4, 4, 4, 4, 4]; ...
          'chain', c.chain, [744, 1488, 2976, 5952, 11904, 23808]; ...
          'chain levels', c.chain_levels, [3, 6, 12, 24, 48, 96]};
  for k = 1:rows (show)
    for w = 1:6
      same (sprintf ('RS(544,514), %d symbols per clock, %s', widths(w), show{k, 1}), show{k, 2}(w), show{k, 3}(w));
    end
  end
  g497 = generator (a_to (497 + (0:29)));
  same ('distinct products at b = 0', distinct_cost (generator (a_to (0:29))), 1125);
  same ('distinct products at b = 497', distinct_cost (g497), 566);
  require ('the generator at b = 497 is its own reversal', palindrome (g497));
  section ('The link at 425 Gb/s');
  same ('clock in kHz with 64 symbols of 10 bits', floor (425e6 / 640), 664062);
  same ('remainder of that division', mod (425e6, 640), 320);
  same ('words of 32 symbols in 544', 544 / 32, 17);
  same ('message symbols in the last word', mod (514, 32), 2);
  same ('picoseconds for 17 clocks', floor (17 * 640 * 1000 / 425), 25600);
  same ('syndrome cells'' constant multipliers, two codewords', 2 * 30 * 32, 1920);
  same ('syndrome XOR gates, two codewords', 2 * c.flat(6), 86378);
  same ('direct encoder XOR gates, two codewords', 2 * c.direct(6), 97016);
  same ('value encoder XOR gates, two codewords', 2 * c.values(6), 174946);
  same ('two-input OR gates that test 300 bits', 30 * 10 - 1, 299);
  same ('levels of those OR gates', levels (300), 9);
end

use_field (4, 19);
check_serial ();
check_palindromes ();
use_field (4, 19);
check_wide ();
check_values ();
check_syndromes ();
check_link ();
printf ('\nAll chapter 66 numbers reproduced.\n');
