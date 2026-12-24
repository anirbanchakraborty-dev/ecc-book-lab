% Reproduce every number in chapter 60 of Error Correction Coding,
% "Syndromes and the Key Equation", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch60_syndromes_and_the_key_equation.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch60_syndromes_and_the_key_equation.py and prints the same lines, which
% tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary word is a row whose entry i + 1 is the coefficient of x^i,
% and bit strings print the highest power first. A nonzero field element prints
% as its exponent of alpha. A polynomial over a field is a row that starts with
% the constant term. The error-locator polynomial is the product of (1 + X x)
% over the locators X, so its roots are the inverses of the locators.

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

function s = listed (v)
  if (isempty (v))
    s = 'none';
  else
    s = jn (v);
  end
end

function s = bits (a)
  s = char (fliplr (a) + 48);
end

function a = remainder (a, g)
  d = numel (g) - 1;
  for i = numel (a):-1:d + 1
    if (a(i))
      a(i - d:i) = mod (a(i - d:i) + g, 2);
    end
  end
  a = a(1:d);
end

function P = patterns (n, e)
  % All sets of e positions out of 0 to n - 1, one to a row.
  if (e == 0)
    P = zeros (1, 0);
  else
    P = nchoosek (0:n - 1, e);
  end
end

function v = fold (list)
  v = 0;
  for a = list
    v = bitxor (v, a);
  end
end

% Fields. The first argument n of these functions is the length of the code: 15
% stands for GF(16) and 23 for GF(2048).

function [ex, lg, s] = field (n)
  persistent E15 L15 E23 L23;
  if (isempty (E15))
    [E15, L15] = tables (4, 19);
    [E23, L23] = tables (11, 2053);
  end
  if (n == 15)
    ex = E15; lg = L15; s = 1;
  else
    ex = E23; lg = L23; s = 89;
  end
end

function [e, l] = tables (m, p)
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
end

function r = times (n, a, b)
  if (a == 0 || b == 0)
    r = 0;
  else
    [ex, lg] = field (n);
    r = ex(mod (lg(a + 1) + lg(b + 1), numel (ex)) + 1);
  end
end

function r = raise (n, a, e)
  if (a == 0)
    r = 0;
  else
    [ex, lg] = field (n);
    r = ex(mod (lg(a + 1) * e, numel (ex)) + 1);
  end
end

function r = mul (a, b)
  r = times (15, a, b);
end

function r = power_of (a, e)
  r = raise (15, a, e);
end

function r = inverse (a)
  r = raise (15, a, 14);
end

function r = at (j)
  ex = field (15);
  r = ex(mod (j, 15) + 1);
end

function s = names_in (n, v)
  [~, lg] = field (n);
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

function s = names (v)
  s = names_in (15, v);
end

function pos = places_in (n, poly)
  % The positions i for which beta^(-i) is a root.
  [ex, lg, s] = field (n);
  v = zeros (1, n);
  for k = 1:numel (poly)
    if (poly(k))
      v = bitxor (v, ex(mod (lg(poly(k) + 1) - (0:n - 1) * (k - 1) * s, numel (ex)) + 1));
    end
  end
  pos = find (v == 0) - 1;
end

function pos = places (poly)
  pos = places_in (15, poly);
end

% Syndromes and the locator polynomial

function s = spectrum (errors, count)
  % S_1 to S_count for rows of position and value over GF(16).
  s = zeros (1, count);
  for j = 1:count
    for i = 1:rows (errors)
      s(j) = bitxor (s(j), mul (errors(i, 2), at (errors(i, 1) * j)));
    end
  end
end

function s = binary (positions, count)
  ex = field (15);
  s = zeros (1, count);
  for i = positions
    s = bitxor (s, ex(mod (i * (1:count), 15) + 1));
  end
end

function s = syndrome (positions, j)
  % A syndrome of length 23.
  [ex, ~, step] = field (23);
  s = fold (ex(mod (positions * j * step, 2047) + 1));
end

function p = locator (positions)
  p = 1;
  for i = positions
    low = p;
    for k = 1:numel (p)
      low(k) = mul (p(k), at (i));
    end
    p = bitxor ([p 0], [0 low]);
  end
end

function p = direct (s1, s3, s5)
  % The locator polynomial for at most three errors in a binary code, or an empty row.
  a = bitxor (power_of (s1, 3), s3);
  if (a == 0)
    if (s5 != power_of (s1, 5))
      p = [];
    elseif (s1)
      p = [1 s1];
    else
      p = 1;
    end
    return;
  end
  l2 = mul (bitxor (mul (power_of (s1, 2), s3), s5), inverse (a));
  l3 = bitxor (a, mul (s1, l2));
  if (l3)
    p = [1 s1 l2 l3];
  else
    p = [1 s1 l2];
  end
end

function [found, ok] = decode (s1, s3, s5)
  p = direct (s1, s3, s5);
  found = [];
  ok = ! isempty (p);
  if (ok)
    found = places (p);
    ok = numel (found) == numel (p) - 1;
  end
end

function M = hankel_of (s, m)
  M = zeros (m);
  for i = 1:m
    M(i, :) = s(i:i + m - 1);
  end
end

function d = determinant (M)
  m = rows (M);
  if (m == 1)
    d = M;
    return;
  end
  d = 0;
  for j = 1:m
    minor = M(2:m, [1:j - 1, j + 1:m]);
    d = bitxor (d, mul (M(1, j), determinant (minor)));
  end
end

function [x, mults, inversions] = eliminate (M, b)
  % Gaussian elimination over GF(16) that counts multiplications and inversions.
  m = rows (M);
  M = [M, b(:)];
  mults = 0;
  inversions = 0;
  pivots = zeros (1, m);
  for p = 1:m
    k = p - 1 + find (M(p:m, p), 1);
    M([p k], :) = M([k p], :);
    inversions += 1;
    pivots(p) = inverse (M(p, p));
    for i = p + 1:m
      f = mul (M(i, p), pivots(p));
      mults += 1;
      for j = p + 1:m + 1
        M(i, j) = bitxor (M(i, j), mul (f, M(p, j)));
        mults += 1;
      end
    end
  end
  x = zeros (1, m);
  for p = m:-1:1
    v = M(p, m + 1);
    for j = p + 1:m
      v = bitxor (v, mul (M(p, j), x(j)));
      mults += 1;
    end
    x(p) = mul (v, pivots(p));
    mults += 1;
  end
end

function p = pgz (s, t)
  % The locator polynomial of at most t errors from S_1 to S_2t.
  p = 1;
  for m = t:-1:1
    if (determinant (hankel_of (s, m)))
      x = eliminate (hankel_of (s, m), s(m + 1:2 * m));
      p = [1, fliplr(x)];
      return;
    end
  end
end

function out = times_mod (a, b, n)
  out = zeros (1, n);
  for i = 1:numel (a)
    for j = 1:numel (b)
      if (i + j - 1 <= n)
        out(i + j - 1) = bitxor (out(i + j - 1), mul (a(i), b(j)));
      end
    end
  end
end

function v = newton (p, s, k)
  % The left side of identity k, S_k + L_1 S_(k-1) + ... + k L_k.
  v = 0;
  if (mod (k, 2) && k < numel (p))
    v = p(k + 1);
  end
  for i = 1:min (k, numel (p))
    v = bitxor (v, mul (p(i), s(k - i + 1)));
  end
end

% The Golay code

function p = golay_locator (s1, s3, s9)
  a = bitxor (raise (23, s1, 3), s3);
  if (a == 0)
    if (s1)
      p = [1 s1];
    else
      p = 1;
    end
    return;
  end
  d = bitxor (times (23, a, a), times (23, bitxor (s9, raise (23, s1, 9)), raise (23, a, 2046)));
  l2 = bitxor (raise (23, s1, 2), raise (23, d, 1365));
  l3 = bitxor (a, times (23, s1, l2));
  if (l3)
    p = [1 s1 l2 l3];
  else
    p = [1 s1 l2];
  end
end

function found = golay_decode (positions)
  found = places_in (23, golay_locator (syndrome (positions, 1), syndrome (positions, 3), syndrome (positions, 9)));
end

function out = fates ()
  % Rows for the weights 0 to 15 with the patterns corrected, miscorrected and detected.
  E = 0:2 ^ 15 - 1;
  weight = zeros (size (E));
  index = zeros (size (E));
  for i = 0:14
    on = bitand (floor (E / 2 ^ i), 1);
    s = binary (i, 5);
    weight += on;
    index = bitxor (index, on * (s(1) + 16 * s(3) + 256 * s(5)));
  end
  table = zeros (1, 4096) - 1;
  for k = unique (index)
    [found, ok] = decode (mod (k, 16), mod (floor (k / 16), 16), floor (k / 256));
    if (ok)
      table(k + 1) = sum (2 .^ found);
    end
  end
  got = table(index + 1);
  out = zeros (16, 3);
  for w = 0:15
    here = weight == w;
    out(w + 1, :) = [sum(here & got == E), sum(here & got >= 0 & got != E), sum(here & got < 0)];
  end
end

function c = elimination_cost (m)
  c = (m - 1) * m * (2 * m - 1) / 6 + m * (m - 1) + m * (m + 1) / 2;
end

function out = solutions (s)
  out = zeros (0, 2);
  for a = 0:15
    for b = 0:15
      if (! any (times_mod ([1 a b], s, 4)(3:4)))
        out(end + 1, :) = [a b];
      end
    end
  end
end

THREE = [1 6 13];
TWO = [4 10];
ONE = 5;
GOLAY_THREE = [2 10 19];
SYMBOL_ERRORS = [3 at(5); 10 at(9)];

section ('Three errors in the (15,5) code');
g = 1;
for i = [1 2 3 4 5 6 8 9 10 12]
  low = g;
  for k = 1:numel (g)
    low(k) = mul (g(k), at (i));
  end
  g = bitxor ([0 g], [low 0]);
end
shifted = [zeros(1, 10), fliplr('10110' - 48)];
codeword = shifted;
codeword(1:10) = remainder (shifted, g);
received = codeword;
received(THREE + 1) = 1 - received(THREE + 1);
same ('generator polynomial', bits (g), '10100110111');
same ('codeword for the message 10110', bits (codeword), '101100100011110');
same ('received word', bits (received), '111100101011100');
s = binary (THREE, 6);
require ('syndromes of the word equal syndromes of the errors', isequal (s, binary (find (received) - 1, 6)));
same ('exponents of S1 to S6', names (s), '4 8 9 1 0 3');
p = mul (bitxor (s(3), power_of (s(1), 3)), inverse (s(1)));
same ('exponent of the constant term of the two-error quadratic', names (p), '4');
found = [];
for i = 0:14
  if (fold ([at(2 * i), mul(s(1), at (i)), p]) == 0)
    found(end + 1) = i;
  end
end
same ('positions the two-error quadratic gives', listed (found), 'none');

section ('The direct solution for at most three errors');
a = bitxor (power_of (s(1), 3), s(3));
same ('exponent of A = S1^3 + S3', names (a), '8');
same ('exponent of S1^2 S3 + S5', names (bitxor (mul (power_of (s(1), 2), s(3)), s(5))), '8');
poly = direct (s(1), s(3), s(5));
same ('exponents of the locator polynomial, constant term first', names (poly), '0 4 0 5');
require ('the product over the three locators is the same polynomial', isequal (poly, locator (THREE)));
same ('exponents of the roots', listed (sort (mod (-places (poly), 15))), '2 9 14');
same ('positions in error', listed (places (poly)), '1 6 13');
same (['exponents of S1 to S6 for errors at ' jn(TWO)], names (binary (TWO, 6)), '2 4 11 8 zero 7');
same (['exponents of S1 to S6 for errors at ' jn(ONE)], names (binary (ONE, 6)), '5 10 0 5 10 0');
s = binary (TWO, 6);
a = bitxor (power_of (s(1), 3), s(3));
same ('exponent of A for errors at 4 10', names (a), '1');
l2 = mul (bitxor (mul (power_of (s(1), 2), s(3)), s(5)), inverse (a));
same ('exponent of L2 for errors at 4 10', names (l2), '14');
same ('L3 for errors at 4 10', names (bitxor (a, mul (s(1), l2))), 'zero');
s = binary (ONE, 6);
same ('A for an error at 5', names (bitxor (power_of (s(1), 3), s(3))), 'zero');
right = 0;
for e = 0:3
  for pos = patterns (15, e)'
    s = binary (pos', 5);
    right += isequal (sort (decode (s(1), s(3), s(5))(:)'), pos(:)');
  end
end
same ('patterns of at most three errors corrected, of 576', right, 576);

section ('The syndrome matrix');
cases = {THREE, '4 12 6'; TWO, '2 3 zero'; ONE, '5 zero zero'};
for c = 1:3
  s = binary (cases{c, 1}, 6);
  d = [determinant(hankel_of (s, 1)), determinant(hankel_of (s, 2)), determinant(hankel_of (s, 3))];
  same (['determinants for m = 1, 2, 3 with errors at ' jn(cases{c, 1})], names (d), cases{c, 2});
end
stated = {'1 1 1', '0 15 15', '0 0 105', '35 35 0'};
agree = 0;
for e = 0:3
  P = patterns (15, e);
  row = [0 0 0];
  for r = 1:rows (P)
    s = binary (P(r, :), 6);
    for m = 1:3
      row(m) += determinant (hankel_of (s, m)) == 0;
    end
    agree += isequal (pgz (s, 3), locator (P(r, :)));
  end
  same (sprintf ('patterns of %d errors with a singular matrix, m = 1, 2, 3', e), row, stated{e + 1});
end
same ('patterns for which the matrix method gives the locator polynomial', agree, 576);

section ('Errors with values in GF(16)');
s = spectrum (SYMBOL_ERRORS, 4);
same ('exponents of S1 to S4', names (s), '5 10 4 10');
same ('exponent of the determinant for m = 2', names (determinant (hankel_of (s, 2))), '6');
poly = pgz (s, 2);
same ('exponents of the locator polynomial', names (poly), '0 12 13');
pos = places (poly);
same ('positions in error', listed (pos), '3 10');
y = eliminate ([at(pos(1)), at(pos(2)); at(2 * pos(1)), at(2 * pos(2))], s(1:2));
same ('exponents of the error values', names (y), '5 9');
right = 0;
total = 0;
P = patterns (15, 2);
for r = 1:rows (P)
  want = locator (P(r, :));
  for u = 1:15
    for v = 1:15
      if (mod (u + v + sum (P(r, :)), 5) == 0)
        total += 1;
        right += isequal (pgz (spectrum ([P(r, 1) u; P(r, 2) v], 4), 2), want);
      end
    end
  end
end
same ('two-error cases tried', total, 4725);
same ('of these, given the right locator polynomial', right, 4725);

section ('Newton''s identities');
good = 0;
for e = 0:3
  P = patterns (15, e);
  for r = 1:rows (P)
    s = binary (P(r, :), 12);
    poly = locator (P(r, :));
    ok = true;
    for k = 1:12
      ok = ok && newton (poly, s, k) == 0;
    end
    good += ok;
  end
end
same ('patterns that satisfy identities 1 to 12, of 576', good, 576);
s = zeros (1, 12);
s([1 3 5 7 9]) = [at(1), at(7), at(2), at(12), at(4)];
for k = 2:2:12
  s(k) = power_of (s(k / 2), 2);
end
held = 0;
nonzero = 0;
for a = 0:15
  for b = 0:15
    poly = [1 a b at(3)];
    q = zeros (1, 12);
    for k = 1:12
      q(k) = newton (poly, s, k);
    end
    ok = true;
    for k = 2:2:12
      v = power_of (q(k / 2), 2);
      for i = 1:3
        if (k - i > 0)
          v = bitxor (v, mul (poly(i + 1), q(k - i)));
        end
      end
      ok = ok && v == q(k);
    end
    held += ok;
    nonzero += any (q);
  end
end
same ('arbitrary cases that satisfy the relation for even identities', held, 256);
same ('of these, cases in which some identity fails', nonzero, 256);

section ('The binary (23,12) Golay code');
zeros23 = [];
j = 1;
while (! any (zeros23 == j))
  zeros23(end + 1) = j;
  j = mod (2 * j, 23);
end
same ('zeros', sort (zeros23), '1 2 3 4 6 8 9 12 13 16 18');
same ('squares modulo 23', unique (mod ((1:22) .^ 2, 23)), '1 2 3 4 6 8 9 12 13 16 18');
require ('5 and 7 are not zeros', ! any (zeros23 == 5) && ! any (zeros23 == 7));
same ('2^5 and 2^8 modulo 23', mod ([2 ^ 5, 2 ^ 8], 23), '9 3');
same ('3 times 1365 modulo 2047', mod (3 * 1365, 2047), 1);
s1 = syndrome (GOLAY_THREE, 1);
s3 = syndrome (GOLAY_THREE, 3);
s5 = syndrome (GOLAY_THREE, 5);
s9 = syndrome (GOLAY_THREE, 9);
same ('exponents of S1, S3 and S9 for errors at 2 10 19', names_in (23, [s1 s3 s9]), '938 629 1358');
a = bitxor (raise (23, s1, 3), s3);
d = bitxor (times (23, a, a), times (23, bitxor (s9, raise (23, s1, 9)), raise (23, a, 2046)));
same ('exponent of A', names_in (23, a), 1793);
same ('exponent of D', names_in (23, d), 1881);
same ('exponent of the cube root U', names_in (23, raise (23, d, 1365)), 627);
poly = golay_locator (s1, s3, s9);
same ('exponents of L1, L2 and L3', names_in (23, poly(2:4)), '938 1680 712');
same ('positions in error', listed (places_in (23, poly)), '2 10 19');
require ('the unknown S5 equals S1^5 + A U', s5 == bitxor (raise (23, s1, 5), times (23, a, raise (23, d, 1365))));
stated = [1 23 253 1771];
seen = [];
for e = 0:3
  P = patterns (23, e);
  right = 0;
  for r = 1:rows (P)
    right += isequal (golay_decode (P(r, :))(:)', P(r, :)(:)');
    seen(end + 1) = syndrome (P(r, :), 1);
  end
  same (sprintf ('patterns of %d errors corrected', e), right, stated(e + 1));
end
same ('different values of S1 among those patterns', numel (unique (seen)), 2048);
weight7 = 0;
failures = 0;
P = patterns (23, 4);
for r = 1:rows (P)
  found = golay_decode (P(r, :));
  failures += numel (found) != 3;
  weight7 += numel (setxor (P(r, :), found)) == 7;
end
same ('patterns of four errors that end in a word of weight 7', weight7, 8855);
same ('patterns of four errors that are detected', failures, 0);

section ('The key equation');
same ('exponents of the product modulo x^6, errors at 1 6 13', names (times_mod (locator (THREE), binary (THREE, 6), 6)), ...
      '4 zero 5 zero zero zero');
agree = 0;
for e = 0:3
  P = patterns (15, e);
  for r = 1:rows (P)
    poly = locator (P(r, :));
    p = [poly, zeros(1, 4)];
    agree += isequal (times_mod (poly, binary (P(r, :), 6), 6), [p(2) 0 p(4) 0 0 0]);
  end
end
same ('binary patterns whose evaluator is L1 + L3 x^2, of 576', agree, 576);
s = spectrum (SYMBOL_ERRORS, 4);
same ('exponents of the product modulo x^4, two symbol errors', names (times_mod (pgz (s, 2), s, 4)), '5 4 zero zero');
same ('solutions of degree at most 2 for the two symbol errors', rows (solutions (s)), 1);
found = solutions (spectrum (SYMBOL_ERRORS(1, :), 4));
same ('solutions of degree at most 2 for the symbol error at 3 alone', rows (found), 16);
ok = true;
for r = 1:rows (found)
  ok = ok && any (places ([1, found(r, :)]) == 3);
end
require ('each is a multiple of the true locator polynomial', ok);

section ('More than three errors in the (15,5) code');
stated = {'1 0 0', '15 0 0', '105 0 0', '455 0 0', '0 525 840', '0 1155 1848', '0 3045 1960', '0 3915 2520', ...
          '0 3915 2520', '0 3045 1960', '0 1155 1848', '0 525 840', '0 455 0', '0 105 0', '0 15 0', '0 1 0'};
F = fates ();
for e = 0:15
  same (sprintf ('%d errors: corrected, miscorrected, detected', e), F(e + 1, :), stated{e + 1});
end
same ('4 or more errors: corrected, miscorrected, detected', sum (F(5:16, :)), '0 17856 14336');
same ('syndrome triples within reach of three errors', 1 + 15 + 105 + 455, 576);
same ('syndrome triples out of reach, of 1024', 1024 - 576, 448);
cases = {[0 1 2 4], '2 9 5', '0 2 2 8', '5 8 10'; [0 1 2 3], '12 12 0', '0 12 9 12', 'none'};
for c = 1:2
  s = binary (cases{c, 1}, 5);
  head = ['errors at ' jn(cases{c, 1})];
  same ([head ': exponents of S1, S3 and S5'], names (s([1 3 5])), cases{c, 2});
  same ([head ': exponents of the polynomial formed'], names (direct (s(1), s(3), s(5))), cases{c, 3});
  [found, ok] = decode (s(1), s(3), s(5));
  if (! ok)
    found = [];
  end
  same ([head ': positions the decoder flips'], listed (found), cases{c, 4});
end

section ('Multiplications to solve the m by m system');
stated = [1 1; 2 6; 3 17; 4 36; 8 232; 16 1616]';
for c = stated
  same (sprintf ('m = %d', c(1)), elimination_cost (c(1)), c(2));
end
cases = {2, TWO; 3, THREE};
for c = 1:2
  m = cases{c, 1};
  s = binary (cases{c, 2}, 6);
  [~, mults, inversions] = eliminate (hankel_of (s, m), s(m + 1:2 * m));
  same (sprintf ('counted in a run with m = %d: multiplications, inversions', m), [mults inversions], [elimination_cost(m) m]);
end

section ('Exercises');
s = binary ([0 5 10], 5);
same ('errors at 0 5 10: S1, S3 and S5', names (s([1 3 5])), 'zero 0 zero');
same ('errors at 0 5 10: exponents of the locator polynomial', names (direct (s(1), s(3), s(5))), '0 zero zero 0');
s = binary ([3 8 10], 5);
same ('errors at 3 8 10: S1, S3 and S5', names (s([1 3 5])), '9 0 zero');
same ('errors at 3 8 10: exponents of A and of the polynomial', ...
      names ([bitxor(power_of (s(1), 3), s(3)), direct(s(1), s(3), s(5))]), '11 0 9 7 6');
same ('errors at 3 8 10: positions found', listed (decode (s(1), s(3), s(5))), '3 8 10');
same ('different cubes of nonzero elements of GF(16)', numel (unique (mod (3 * (0:14), 15))), 5);
same ('different cubes of nonzero elements of GF(2048)', numel (unique (mod (3 * (0:2046), 2047))), 2047);
same ('symbol error alpha^2 at 6: exponents of S1 to S4', names (spectrum ([6 at(2)], 4)), '8 14 5 11');

printf ('\nAll chapter 60 numbers reproduced.\n');
