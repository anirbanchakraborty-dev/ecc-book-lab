% Reproduce every number in chapter 37 of Error Correction Coding,
% "Minimal Polynomials and Cyclotomic Cosets", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch37_minimal_polynomials_and_cyclotomic_cosets.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch37_minimal_polynomials_and_cyclotomic_cosets.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. An element of GF(2^m) is a whole number below 2^m whose bit i is
% the coefficient of x^i, and a binary polynomial is held the same way and
% printed high power first, so 10011 is x^4 + x + 1. A polynomial whose
% coefficients lie in GF(2^m) is a row of field elements, constant term first.
% Every whole number used stays below 2^53, so a double holds it exactly. The
% one product that would not, x^63 + 1, is formed as a row of bits instead.
%
% Several results take a different road from the Python route, so that the two
% routes check each other rather than repeat each other. Field products come
% from a table of logarithms rather than from shift and XOR. A minimal
% polynomial is found by searching for the least monic binary polynomial that
% vanishes at the element, rather than by row reduction. Irreducibility and
% primitivity use Rabin's test and the prime-factor test of the order rather
% than trial division and stepping the powers of x. The coset counts come from
% the necklace formulas, a BCH generator is a running lcm formed through the
% polynomial gcd, a BCH dimension is read from the closure of the exponents
% under doubling, and the numbers of divisors of x^7 + 1 and x^15 + 1 come
% from the count of distinct factors. A table indexed by a field element or an
% exponent is stored one place to the right, because Octave counts from 1.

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

function s = words (v, w)
  s = strjoin (arrayfun (@(x) dec2bin (x, w), v(:)', 'UniformOutput', false), ' ');
end

function s = pbits_list (v)
  s = strjoin (arrayfun (@(x) dec2bin (x), v(:)', 'UniformOutput', false), ' ');
end


% Binary polynomials on whole numbers ------------------------------------------

function d = deg2 (a)
  if (a == 0)
    d = -1;
  else
    [~, e] = log2 (a);
    d = e - 1;
  end
end

function r = clmul (a, b)
  r = 0;
  while (b > 0)
    if (mod (b, 2) == 1)
      r = bitxor (r, a);
    end
    a = a * 2;
    b = floor (b / 2);
  end
end

function [q, f] = pdiv (f, g)
  % Quotient and remainder of f by g over GF(2).
  q = 0;
  dg = deg2 (g);
  while (f > 0 && deg2 (f) >= dg)
    s = deg2 (f) - dg;
    q = bitxor (q, 2 ^ s);
    f = bitxor (f, g * 2 ^ s);
  end
end

function r = mod2 (f, g)
  [~, r] = pdiv (f, g);
end

function a = pgcd (a, b)
  while (b > 0)
    r = mod2 (a, b);
    a = b;
    b = r;
  end
end

function l = plcm (a, b)
  q = pdiv (a, pgcd (a, b));
  l = clmul (q, b);
end

function r = pmulmod (a, b, p)
  r = mod2 (clmul (a, b), p);
end

function r = ppowmod (a, e, p)
  r = 1;
  a = mod2 (a, p);
  while (e > 0)
    if (mod (e, 2) == 1)
      r = pmulmod (r, a, p);
    end
    a = pmulmod (a, a, p);
    e = floor (e / 2);
  end
end

function t = is_irr (f)
  % Rabin's test: x^(2^d) = x modulo f, and x^(2^(d/r)) - x shares no factor
  % with f for each prime r dividing the degree d.
  d = deg2 (f);
  t = false;
  if (d < 1)
    return;
  end
  xp = mod2 (2, f);
  v = xp;
  for i = 1:d
    v = pmulmod (v, v, f);
  end
  if (v ~= xp)
    return;
  end
  if (d > 1)
    primes_of_d = unique (factor (d));
  else
    primes_of_d = [];
  end
  for r = primes_of_d
    v = xp;
    for i = 1:(d / r)
      v = pmulmod (v, v, f);
    end
    if (deg2 (pgcd (f, bitxor (v, xp))) > 0)
      return;
    end
  end
  t = true;
end

function f = first_primitive (m)
  % The smallest degree-m polynomial that passes Rabin's test and whose root x
  % has order 2^m - 1, tested through the prime factors of 2^m - 1.
  n = 2 ^ m - 1;
  ps = unique (factor (n));
  for f = (2 ^ m + 1):2:(2 ^ (m + 1) - 1)
    if (~is_irr (f))
      continue;
    end
    ok = true;
    for r = ps
      if (ppowmod (2, n / r, f) == 1)
        ok = false;
        break;
      end
    end
    if (ok)
      return;
    end
  end
  error ('no primitive polynomial of degree %d', m);
end

function r = reciprocal (f)
  r = bin2dec (fliplr (dec2bin (f)));
end

function w = popcount (v, nbits)
  w = zeros (size (v));
  for b = 0:(nbits - 1)
    w = w + (bitand (v, 2 ^ b) > 0);
  end
end

function v = pvec (f)
  % Bits of f, constant term first.
  v = bitget (f, 1:(deg2 (f) + 1));
end

function v = prodvec (fs)
  v = 1;
  for f = fs
    v = mod (conv (v, pvec (f)), 2);
  end
end

function r = product2 (fs)
  r = 1;
  for f = fs
    r = clmul (r, f);
  end
end


% GF(2^m) through tables of logarithms -----------------------------------------

function F = mkfield (p)
  m = deg2 (p);
  n = 2 ^ m - 1;
  ex = zeros (1, n);
  lg = -ones (1, n + 1);
  v = 1;
  for k = 0:(n - 1)
    ex(k + 1) = v;
    lg(v + 1) = k;
    v = v * 2;
    if (v > n)
      v = bitxor (v, p);
    end
  end
  if (any (lg(2:end) < 0))
    error ('%d is not primitive', p);
  end
  F = struct ('p', p, 'm', m, 'n', n, 'ex', ex, 'lg', lg);
end

function v = al (k, F)
  v = F.ex(mod (k, F.n) + 1);
end

function c = fmul (a, b, F)
  if (a == 0 || b == 0)
    c = 0;
  else
    c = F.ex(mod (F.lg(a + 1) + F.lg(b + 1), F.n) + 1);
  end
end

function c = fpow (a, e, F)
  if (e == 0)
    c = 1;
  elseif (a == 0)
    c = 0;
  else
    c = F.ex(mod (F.lg(a + 1) * e, F.n) + 1);
  end
end

function k = elt_order (v, F)
  % alpha^j has order n / gcd(j, n).
  k = F.n / gcd (F.lg(v + 1), F.n);
end

function out = ext_mul (f, g, F)
  out = zeros (1, numel (f) + numel (g) - 1);
  for i = 1:numel (f)
    for j = 1:numel (g)
      out(i + j - 1) = bitxor (out(i + j - 1), fmul (f(i), g(j), F));
    end
  end
end

function P = ext_from_roots (roots, F)
  P = 1;
  for r = roots
    P = ext_mul (P, [r 1], F);
  end
end

function b = as_binary (P)
  if (any (P ~= 0 & P ~= 1))
    b = -1;
  else
    b = sum (P .* 2 .^ (0:(numel (P) - 1)));
  end
end

function s = ext_str (P, F)
  terms = {};
  for k = (numel (P) - 1):-1:0
    c = P(k + 1);
    if (c == 0)
      continue;
    end
    if (c == 1)
      coef = '';
    else
      coef = sprintf ('a^%d', F.lg(c + 1));
    end
    if (k == 0 && c == 1)
      coef = '1';
    end
    if (k == 0)
      mono = '';
    elseif (k == 1)
      mono = 'x';
    else
      mono = sprintf ('x^%d', k);
    end
    if (~isempty (coef) && ~isempty (mono))
      sep = ' ';
    else
      sep = '';
    end
    terms{end + 1} = [coef sep mono];
  end
  s = strjoin (terms, ' + ');
end

function t = trace_of (a, F)
  % The sum of a^(2^i), each power read from the logarithm table.
  t = 0;
  for i = 0:(F.m - 1)
    t = bitxor (t, fpow (a, 2 ^ i, F));
  end
end


% Classes, cosets and minimal polynomials --------------------------------------

function out = conj_class (a, F)
  out = [];
  v = a;
  do
    out(end + 1) = v;
    v = fmul (v, v, F);
  until (v == a)
end

function out = coset (s, n)
  out = [];
  v = mod (s, n);
  while (~any (out == v))
    out(end + 1) = v;
    v = mod (2 * v, n);
  end
end

function cs = cosets (n)
  cs = {};
  seen = false (1, n);
  for s = 0:(n - 1)
    if (~seen(s + 1))
      c = coset (s, n);
      seen(c + 1) = true;
      cs{end + 1} = c;
    end
  end
end

function s = coset_str (n)
  s = strjoin (cellfun (@jn, cosets (n), 'UniformOutput', false), ' | ');
end

function r = rotate_left (s, m)
  r = bitand (bitor (s * 2, floor (s / 2 ^ (m - 1))), 2 ^ m - 1);
end

function z = closure (S, n)
  % The smallest set holding S that doubling modulo n maps into itself.
  z = false (1, n);
  z(mod (S, n) + 1) = true;
  while (true)
    idx = find (z) - 1;
    z2 = z;
    z2(mod (2 * idx, n) + 1) = true;
    if (isequal (z2, z))
      return;
    end
    z = z2;
  end
end

function f = minpoly_orbit (a, F)
  f = as_binary (ext_from_roots (conj_class (a, F), F));
end

function f = minpoly_search (a, F)
  % The least-degree monic binary polynomial that vanishes at a, found by
  % trying every lower part c for each degree d in turn.
  pw = zeros (1, F.m + 1);
  for i = 0:F.m
    pw(i + 1) = fpow (a, i, F);
  end
  for d = 1:F.m
    C = 0:(2 ^ d - 1);
    vals = pw(d + 1) * ones (size (C));
    for i = 0:(d - 1)
      mask = bitand (C, 2 ^ i) > 0;
      vals(mask) = bitxor (vals(mask), pw(i + 1));
    end
    hit = find (vals == 0, 1);
    if (~isempty (hit))
      f = 2 ^ d + C(hit);
      return;
    end
  end
  error ('no dependence found');
end

function v = eval_binary (f, a, F)
  % The value of the binary polynomial f at the field element a.
  v = 0;
  for i = 0:deg2 (f)
    if (bitget (f, i + 1))
      v = bitxor (v, fpow (a, i, F));
    end
  end
end

function fs = factors_of_xn (n, F)
  beta = al (F.n / n, F);
  cs = cosets (n);
  fs = zeros (1, numel (cs));
  for i = 1:numel (cs)
    roots = arrayfun (@(s) fpow (beta, s, F), cs{i});
    fs(i) = as_binary (ext_from_roots (roots, F));
  end
end

function g = bch_gen (n, t, F)
  % A running lcm of the minimal polynomials of beta, beta^2, ..., beta^(2t).
  beta = al (F.n / n, F);
  g = 1;
  for i = 1:(2 * t)
    g = plcm (g, minpoly_search (fpow (beta, i, F), F));
  end
end

function k = bch_dim (n, t)
  k = n - sum (closure (1:(2 * t), n));
end

function k = order_mod (a, n)
  k = 1;
  v = mod (a, n);
  while (v ~= 1)
    v = mod (v * a, n);
    k = k + 1;
  end
end

function r = phi (n)
  r = sum (gcd (1:n, n) == 1);
end

function r = mobius (n)
  if (n == 1)
    r = 1;
    return;
  end
  f = factor (n);
  if (numel (unique (f)) < numel (f))
    r = 0;
  else
    r = (-1) ^ numel (f);
  end
end

function Fs = fields_upto (mmax)
  Fs = cell (1, mmax);
  for m = 2:mmax
    Fs{m} = mkfield (first_primitive (m));
  end
end


% Checks -----------------------------------------------------------------------

function check_opening ()
  section ('Opening: pairing the conjugates of alpha^3 in GF(16)');
  F = mkfield (19);
  a = @(k) al (k, F);
  same ('(x + a^3)(x + a^6)', ext_str (ext_from_roots ([a(3) a(6)], F), F), 'x^2 + a^2 x + a^9');
  same ('(x + a^3)(x + a^12)', ext_str (ext_from_roots ([a(3) a(12)], F), F), 'x^2 + a^10 x + 1');
  same ('(x + a^6)(x + a^9)', ext_str (ext_from_roots ([a(6) a(9)], F), F), 'x^2 + a^5 x + 1');
  same ('a^3 + a^12 as a word', dec2bin (bitxor (a(3), a(12)), 4), '0111');
  sn ('a^3 + a^12 as a power', F.lg(bitxor (a(3), a(12)) + 1), 10);
  same ('a^5 + a^10 as a word', dec2bin (bitxor (a(5), a(10)), 4), '0001');
  whole = ext_mul (ext_from_roots ([a(3) a(12)], F), ext_from_roots ([a(6) a(9)], F), F);
  same ('product of the two quadratics', ext_str (whole, F), 'x^4 + x^3 + x^2 + x + 1');
end

function check_classes ()
  section ('Conjugacy classes');
  F = mkfield (19);
  a = @(k) al (k, F);
  chain = conj_class (a(3), F);
  same ('squaring chain from a^3, as exponents', jn (F.lg(chain + 1)), '3 6 12 9');
  sizes = arrayfun (@(v) numel (conj_class (v, F)), 0:15);
  same ('elements of GF(16) in classes of size 1, 2, 4', jn ([sum(sizes == 1) sum(sizes == 2) sum(sizes == 4)]), '2 2 12');
  same ('the classes of size 1', words (find (sizes == 1) - 1, 4), '0000 0001');
  same ('the class of size 2', words (conj_class (a(5), F), 4), '0110 0111');
  Fs = fields_upto (8);
  ok_div = true;
  ok_part = true;
  for m = 2:8
    G = Fs{m};
    hits = zeros (1, 2 ^ m);
    for v = 0:(2 ^ m - 1)
      cl = conj_class (v, G);
      ok_div = ok_div && mod (m, numel (cl)) == 0 && numel (unique (cl)) == numel (cl);
      if (v == min (cl))
        hits(cl + 1) = hits(cl + 1) + 1;
      end
    end
    ok_part = ok_part && all (hits == 1);
  end
  require ('every class size divides m, for m = 2 to 8', ok_div);
  require ('the classes partition GF(2^m), for m = 2 to 8', ok_part);
end

function check_cosets ()
  section ('Cyclotomic cosets');
  same ('cosets modulo 15', coset_str (15), '0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11');
  chain = zeros (1, 4);
  v = 3;
  for i = 1:4
    chain(i) = v;
    v = rotate_left (v, 4);
  end
  same ('rotations of 0011', words (chain, 4), '0011 0110 1100 1001');
  same ('rotations of 0101', words ([5 rotate_left(5, 4)], 4), '0101 1010');
  ok = true;
  for m = 2:10
    s = 0:(2 ^ m - 2);
    ok = ok && all (rotate_left (s, m) == mod (2 * s, 2 ^ m - 1));
  end
  require ('doubling mod 2^m - 1 is rotation, for m = 2 to 10', ok);
  % Necklaces of m bits number (1/m) sum phi(d) 2^(m/d), and the all-ones
  % necklace is the zero coset again. Aperiodic necklaces number
  % (1/m) sum mu(d) 2^(m/d).
  allc = zeros (1, 9);
  full = zeros (1, 9);
  for m = 2:10
    ds = find (mod (m, 1:m) == 0);
    allc(m - 1) = sum (arrayfun (@(d) phi (d) * 2 ^ (m / d), ds)) / m - 1;
    full(m - 1) = sum (arrayfun (@(d) mobius (d) * 2 ^ (m / d), ds)) / m;
  end
  same ('cosets modulo 2^m - 1, m = 2 to 10', jn (allc), '2 3 5 7 13 19 35 59 107');
  same ('of those, cosets of the full size m', jn (full), '1 2 3 6 9 18 30 56 99');
  same ('(2^5 - 2)/5 and (2^7 - 2)/7', jn ([(2 ^ 5 - 2) / 5, (2 ^ 7 - 2) / 7]), '6 18');
  same ('cosets modulo 7', coset_str (7), '0 | 1 2 4 | 3 6 5');
  same ('cosets modulo 31', coset_str (31), ...
        '0 | 1 2 4 8 16 | 3 6 12 24 17 | 5 10 20 9 18 | 7 14 28 25 19 | 11 22 13 26 21 | 15 30 29 27 23');
  same ('coset sizes modulo 63', jn (cellfun (@numel, cosets (63))), '1 6 6 6 6 3 6 6 6 2 6 3 6');
  same ('order of 2 modulo 9, 21 and 23', jn (arrayfun (@(n) order_mod (2, n), [9 21 23])), '6 6 11');
  same ('cosets modulo 23', coset_str (23), ...
        '0 | 1 2 4 8 16 9 18 13 3 6 12 | 5 10 20 17 11 22 21 19 15 7 14');
end

function check_minimal ()
  section ('Minimal polynomials');
  F = mkfield (19);
  a = @(k) al (k, F);
  same ('1, a^5, a^10 as words', words ([1 a(5) a(10)], 4), '0001 0110 0111');
  same ('their sum', dec2bin (bitxor (bitxor (1, a(5)), a(10)), 4), '0000');
  same ('1, a^3, a^6, a^9, a^12 as words', words ([a(0) a(3) a(6) a(9) a(12)], 4), '0001 1000 1100 1010 1111');
  s = 0;
  for k = [0 3 6 9 12]
    s = bitxor (s, a(k));
  end
  same ('their sum', dec2bin (s, 4), '0000');
  same ('M of a^5 by linear dependence', dec2bin (minpoly_search (a(5), F)), '111');
  same ('M of a^3 by linear dependence', dec2bin (minpoly_search (a(3), F)), '11111');
  same ('M of 0', dec2bin (minpoly_orbit (0, F)), '10');
  reps = [0 1 3 5 7];
  same ('M over the cosets 0, 1, 3, 5, 7 (orbit products)', ...
        pbits_list (arrayfun (@(s) minpoly_orbit (a(s), F), reps)), '11 10011 11111 111 11001');
  same ('the same five by linear dependence', ...
        pbits_list (arrayfun (@(s) minpoly_search (a(s), F), reps)), '11 10011 11111 111 11001');
  Fs = fields_upto (8);
  ok = true;
  for m = 2:8
    G = Fs{m};
    for v = 0:(2 ^ m - 1)
      cl = conj_class (v, G);
      if (v ~= min (cl))
        continue;
      end
      mo = minpoly_orbit (v, G);
      ms = minpoly_search (v, G);
      ok = ok && mo == ms && mo > 0 && is_irr (mo) && deg2 (mo) == numel (cl);
      ok = ok && all (arrayfun (@(c) eval_binary (mo, c, G), cl) == 0);
    end
  end
  require ('orbit product = dependence, irreducible, degree = class size', ok);
  same ('primitive polynomials found for m = 2 to 8', ...
        pbits_list (arrayfun (@first_primitive, 2:8)), '111 1011 10011 100101 1000011 10000011 100011101');
end

function check_factoring ()
  section ('Factoring x^n - 1');
  F16 = mkfield (19);
  f15 = factors_of_xn (15, F16);
  same ('factors of x^15 + 1 over the cosets mod 15', pbits_list (f15), '11 10011 11111 111 11001');
  same ('degrees', jn (arrayfun (@deg2, f15)), '1 4 4 2 4');
  same ('their product', dec2bin (product2 (f15)), ['1' repmat('0', 1, 14) '1']);
  F8 = mkfield (11);
  f7 = factors_of_xn (7, F8);
  same ('factors of x^7 + 1', pbits_list (f7), '11 1011 1101');
  F2048 = mkfield (2053);
  f23 = factors_of_xn (23, F2048);
  same ('factors of x^23 + 1 (field x^11 + x^2 + 1)', pbits_list (f23), '11 101011100011 110001110101');
  require ('product of the three is x^23 + 1', product2 (f23) == 2 ^ 23 + 1);
  require ('both degree-11 factors are irreducible', is_irr (f23(2)) && is_irr (f23(3)));
  require ('the two degree-11 factors are reciprocals', reciprocal (f23(2)) == f23(3));
  Fs = fields_upto (12);
  ok = true;
  for n = 3:2:63
    m = order_mod (2, n);
    if (m > 12)
      continue;
    end
    fs = factors_of_xn (n, Fs{m});
    ok = ok && isequal (prodvec (fs), [1 zeros(1, n - 1) 1]);
    ok = ok && all (fs > 0) && all (arrayfun (@is_irr, fs));
    ok = ok && numel (unique (fs)) == numel (fs);
    ok = ok && isequal (arrayfun (@deg2, fs), cellfun (@numel, cosets (n)));
  end
  require ('the coset factorization of x^n + 1, odd n < 64, m <= 12', ok);
  same ('(x^3 + 1)^2', dec2bin (clmul (9, 9)), '1000001');
  same ('(x^3 + 1)^4', dec2bin (product2 ([9 9 9 9])), '1000000000001');
  % x^n + 1 has no repeated factor for odd n, so each divisor picks a subset
  % of the distinct irreducible factors.
  same ('divisors of x^7 + 1 and of x^15 + 1', jn ([2 ^ numel(f7), 2 ^ numel(f15)]), '8 32');
  U = 1:(2 ^ 12 - 1);
  for g = f23(2:3)
    cw = zeros (size (U));
    for b = 0:11
      mask = bitand (U, 2 ^ b) > 0;
      cw(mask) = bitxor (cw(mask), g * 2 ^ b);
    end
    sn (sprintf ('min weight of the code generated by %s', dec2bin (g)), min (popcount (cw, 23)), 7);
  end
end

function check_trace ()
  section ('The trace and the norm');
  F = mkfield (19);
  a = @(k) al (k, F);
  same ('a^3, a^6, a^12, a^9 as words', words ([a(3) a(6) a(12) a(9)], 4), '1000 1100 1111 1010');
  sn ('Tr(a^3)', trace_of (a(3), F), 1);
  same ('a, a^2, a^4, a^8 as words', words ([a(1) a(2) a(4) a(8)], 4), '0010 0100 0011 0101');
  sn ('Tr(a)', trace_of (a(1), F), 0);
  same ('Tr(a^k), k = 0 to 14', jn (arrayfun (@(k) trace_of (a(k), F), 0:14)), '0 0 0 1 0 0 1 1 0 1 0 1 1 1 1');
  tr = arrayfun (@(v) trace_of (v, F), 0:15);
  same ('elements of GF(16) with trace 0 and trace 1', jn ([sum(tr == 0) sum(tr == 1)]), '8 8');
  require ('Tr(c3 c2 c1 c0) = c3 on all of GF(16)', all (tr == floor ((0:15) / 8)));
  [U, V] = meshgrid (0:15, 0:15);
  require ('Tr is additive on all 256 pairs of GF(16)', ...
           all (all (tr(bitxor (U, V) + 1) == bitxor (tr(U + 1), tr(V + 1)))));
  Fs = fields_upto (8);
  ok = true;
  for m = 2:8
    G = Fs{m};
    q = 2 ^ m;
    t = arrayfun (@(v) trace_of (v, G), 0:(q - 1));
    ok = ok && all (t == 0 | t == 1) && sum (t == 1) == q / 2;
    sq = arrayfun (@(v) fmul (v, v, G), 0:(q - 1));
    ok = ok && all (t(sq + 1) == t);
    mp = zeros (1, q);
    dd = zeros (1, q);
    for v = 0:(q - 1)
      if (mp(v + 1) == 0)
        cl = conj_class (v, G);
        mp(cl + 1) = minpoly_orbit (v, G);
        dd(cl + 1) = numel (cl);
      end
    end
    for v = 0:(q - 1)
      d = dd(v + 1);
      ok = ok && t(v + 1) == mod ((m / d) * bitget (mp(v + 1), d), 2);
    end
  end
  require ('Tr in GF(2), onto, Tr(a^2) = Tr(a), Tr = (m/d) c_(d-1)', ok);
  require ('a^15 = 1 for every nonzero a in GF(16)', all (arrayfun (@(v) ppowmod (v, 15, 19), 1:15) == 1));
  gf4 = find (arrayfun (@(v) fpow (v, 4, F) == v, 0:15)) - 1;
  same ('GF(4) inside GF(16)', words (gf4, 4), '0000 0001 0110 0111');
  same ('Tr_16/4(a) = a + a^4', dec2bin (bitxor (a(1), a(4)), 4), '0001');
  sn ('N_16/4(a) = a^5, as a power', F.lg(fpow (a(1), 5, F) + 1), 5);
  ok = true;
  for v = 0:15
    ok = ok && any (gf4 == bitxor (v, fpow (v, 4, F))) && any (gf4 == fpow (v, 5, F));
  end
  require ('a + a^4 and a^5 lie in GF(4) for all a', ok);
  same ('M of a over GF(4)', ext_str (ext_from_roots ([a(1) a(4)], F), F), 'x^2 + x + a^5');
  same ('M of a^2 over GF(4)', ext_str (ext_from_roots ([a(2) a(8)], F), F), 'x^2 + x + a^10');
  prod = ext_mul (ext_from_roots ([a(1) a(4)], F), ext_from_roots ([a(2) a(8)], F), F);
  same ('their product', ext_str (prod, F), 'x^4 + x + 1');
end

function check_subfield ()
  section ('A first look at subfield subcodes');
  F = mkfield (19);
  a = @(k) al (k, F);
  g = ext_from_roots ([a(1) a(2) a(3) a(4)], F);
  same ('(x + a)(x + a^2)(x + a^3)(x + a^4)', ext_str (g, F), 'x^4 + a^13 x^3 + a^6 x^2 + a^3 x + a^10');
  sn ('dimension over GF(16)', 15 - (numel (g) - 1), 11);
  W = 0:(2 ^ 15 - 1);
  syn = zeros (size (W));
  for j = 0:14
    col = a(j) + 16 * a(2 * j) + 256 * a(3 * j) + 4096 * a(4 * j);
    mask = bitand (W, 2 ^ j) > 0;
    syn(mask) = bitxor (syn(mask), col);
  end
  code = W(syn == 0);
  sn ('binary words with roots a, a^2, a^3, a^4', numel (code), 128);
  wt = popcount (code, 15);
  sn ('their minimum nonzero weight', min (wt(wt > 0)), 5);
  same ('closure of {1, 2, 3, 4} under doubling', jn (find (closure (1:4, 15)) - 1), '1 2 3 4 6 8 9 12');
  gb = clmul (19, 31);
  same ('M1 times M3', dec2bin (gb), '111010001');
  U = 0:127;
  mult = zeros (size (U));
  for b = 0:6
    mask = bitand (U, 2 ^ b) > 0;
    mult(mask) = bitxor (mult(mask), gb * 2 ^ b);
  end
  require ('the 128 words are the multiples of M1 M3', isequal (sort (code), sort (mult)));
end

function check_bch ()
  section ('BCH generators');
  F16 = mkfield (19);
  g15 = arrayfun (@(t) bch_gen (15, t, F16), 1:4);
  same ('length 15, t = 1 to 4', pbits_list (g15), '10011 111010001 10100110111 111111111111111');
  same ('dimensions k for t = 1 to 4', jn (15 - arrayfun (@deg2, g15)), '11 7 5 1');
  ok = true;
  for n = [15 31]
    for i = 1:(n - 1)
      ok = ok && any (coset (i, n) == mod (2 * i, n));
    end
  end
  require ('M_2i = M_i: 2i lies in the coset of i, n = 15 and 31', ok);
  F32 = mkfield (37);
  f31 = factors_of_xn (31, F32);
  same ('M over cosets 1, 3, 5, 7, 11, 15 mod 31', pbits_list (f31(2:end)), ...
        '100101 111101 110111 101111 111011 101001');
  same ('length 31, t = 1 to 3', pbits_list (arrayfun (@(t) bch_gen (31, t, F32), 1:3)), ...
        '100101 11101101001 1000111110101111');
  same ('length 31, k for t = 1 to 8', jn (arrayfun (@(t) 31 - deg2 (bch_gen (31, t, F32)), 1:8)), ...
        '26 21 16 11 11 6 6 1');
  same ('length 63, k for t = 1 to 15', jn (arrayfun (@(t) bch_dim (63, t), 1:15)), ...
        '57 51 45 39 36 30 24 18 18 18 16 10 10 7 7');
end

function check_worked ()
  section ('Worked example: the cyclotomic cosets modulo 21');
  same ('cosets modulo 21', coset_str (21), '0 | 1 2 4 8 16 11 | 3 6 12 | 5 10 20 19 17 13 | 7 14 | 9 18 15');
  same ('their sizes', jn (cellfun (@numel, cosets (21))), '1 6 3 6 2 3');
  F64 = mkfield (67);
  b = @(k) al (k, F64);
  sn ('order of a^3 in GF(64)', elt_order (b(3), F64), 21);
  f21 = factors_of_xn (21, F64);
  same ('factors of x^21 + 1', pbits_list (f21), '11 1010111 1101 1110101 111 1011');
  require ('their product is x^21 + 1', product2 (f21) == 2 ^ 21 + 1);

  section ('Worked example: a minimal polynomial by linear algebra');
  same ('coset of 9 modulo 63', jn (coset (9, 63)), '9 18 36');
  sn ('order of a^9 in GF(64)', elt_order (b(9), F64), 7);
  same ('1, a^9, a^18, a^27 as words', words ([b(0) b(9) b(18) b(27)], 6), '000001 011000 001111 001110');
  same ('1 + a^18 + a^27', dec2bin (bitxor (bitxor (b(0), b(18)), b(27)), 6), '000000');
  same ('M of a^9', dec2bin (minpoly_search (b(9), F64)), '1101');

  section ('Worked example: factoring x^9 + 1');
  same ('cosets modulo 9', coset_str (9), '0 | 1 2 4 8 7 5 | 3 6');
  sn ('order of a^7 in GF(64)', elt_order (b(7), F64), 9);
  same ('factors of x^9 + 1', pbits_list (factors_of_xn (9, F64)), '11 1001001 111');
  same ('(x + 1)(x^2 + x + 1)', dec2bin (clmul (3, 7)), '1001');
  same ('(x^3 + 1)(x^6 + x^3 + 1)', dec2bin (clmul (9, 73)), '1000000001');

  section ('Worked example: trace and norm from GF(16) down to GF(4)');
  F = mkfield (19);
  a = @(k) al (k, F);
  sn ('Tr_16/4(a^3) = a^3 + a^12, as a power', F.lg(bitxor (a(3), a(12)) + 1), 10);
  same ('N_16/4(a^3) = a^15', dec2bin (fpow (a(3), 5, F), 4), '0001');
  same ('M of a^3 over GF(4)', ext_str (ext_from_roots ([a(3) a(12)], F), F), 'x^2 + a^10 x + 1');
  norms = arrayfun (@(v) F.lg(fpow (v, 5, F) + 1), 1:15);
  same ('nonzero a with norm 1, a^5, a^10', jn ([sum(norms == 0) sum(norms == 5) sum(norms == 10)]), '5 5 5');
  rt = arrayfun (@(v) bitxor (v, fpow (v, 4, F)), 0:15);
  same ('a with relative trace 0, 1, a^5, a^10', ...
        jn ([sum(rt == 0) sum(rt == 1) sum(rt == a(5)) sum(rt == a(10))]), '4 4 4 4');

  section ('Worked example: BCH generators of length 31');
  F32 = mkfield (37);
  sn ('M1 M3 M5 degree', deg2 (bch_gen (31, 3, F32)), 15);
  same ('coset of 9 and of 13 modulo 31', jn ([min(coset (9, 31)) min(coset (13, 31))]), '5 11');
end

function check_exercises ()
  section ('Exercises');
  cs = cosets (31);
  same ('ex: cosets modulo 31, count and sizes', jn ([numel(cs) cellfun(@numel, cs)]), '7 1 5 5 5 5 5 5');
  chain = zeros (1, 5);
  v = 11;
  for i = 1:5
    chain(i) = v;
    v = rotate_left (v, 5);
  end
  same ('ex: rotations of 01011', words (chain, 5), '01011 10110 01101 11010 10101');
  same ('ex: as numbers', jn (chain), '11 22 13 26 21');
  F8 = mkfield (11);
  c = @(k) al (k, F8);
  same ('ex: GF(8) A, M of a and of a^3', pbits_list ([minpoly_orbit(c(1), F8) minpoly_orbit(c(3), F8)]), '1011 1101');
  same ('ex: 1, a^6, a^9 in GF(8) A', words ([c(0) c(6) c(9)], 3), '001 101 100');
  same ('ex: their sum', dec2bin (bitxor (bitxor (c(0), c(6)), c(9)), 3), '000');
  same ('ex: Tr(a^k) in GF(8) A, k = 0 to 6', jn (arrayfun (@(k) trace_of (c(k), F8), 0:6)), '1 0 0 1 0 1 1');
  require ('ex: Tr(c2 c1 c0) = c0 on all of GF(8) A', ...
           all (arrayfun (@(v) trace_of (v, F8), 0:7) == mod (0:7, 2)));
  same ('ex: (x + 1)^2 (x^2 + x + 1)^2', dec2bin (product2 ([3 3 7 7])), '1000001');
  same ('ex: (x + 1)^4 (x^2 + x + 1)^4', dec2bin (product2 ([3 3 3 3 7 7 7 7])), '1000000000001');
  same ('ex: M1 M3 M5 for length 15', dec2bin (product2 ([19 31 7])), '10100110111');
  fib = cell (1, 3);
  rs = [0 5 10];
  for i = 1:3
    fib{i} = jn (find (mod (5 * (0:14), 15) == rs(i)) - 1);
  end
  same ('ex: k with 5k = 0, 5, 10 mod 15', strjoin (fib, ' | '), '0 3 6 9 12 | 1 4 7 10 13 | 2 5 8 11 14');
  F = mkfield (19);
  ok = true;
  for k = 0:14
    ok = ok && F.lg(ppowmod (al (k, F), 5, 19) + 1) == mod (5 * k, 15);
  end
  require ('ex: N(a^k) = a^(5k) for every k', ok);
  same ('ex: M of a^14 in GF(16)', dec2bin (minpoly_search (al (14, F), F)), '11001');
  ok = true;
  for p = [19 37 67]
    G = mkfield (p);
    for v = 1:G.n
      inv = G.ex(mod (-G.lg(v + 1), G.n) + 1);
      ok = ok && minpoly_search (inv, G) == reciprocal (minpoly_search (v, G));
    end
  end
  require ('ex: M of 1/a is the reciprocal of M of a, GF(16), GF(32), GF(64)', ok);
end


% Main -------------------------------------------------------------------------

printf ('Chapter 37: Minimal Polynomials and Cyclotomic Cosets\n');
check_opening ();
check_classes ();
check_cosets ();
check_minimal ();
check_factoring ();
check_trace ();
check_subfield ();
check_bch ();
check_worked ();
check_exercises ();
printf ('\nAll chapter 37 numbers reproduced.\n');
