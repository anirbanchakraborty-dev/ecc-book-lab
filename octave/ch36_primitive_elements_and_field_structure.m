% Reproduce every number in chapter 36 of Error Correction Coding,
% "Primitive Elements and Field Structure", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch36_primitive_elements_and_field_structure.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch36_primitive_elements_and_field_structure.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. All the arithmetic is on whole numbers small enough for a double
% to hold exactly, so every comparison is exact. An element of GF(2^m) is a
% whole number below 2^m whose bit i is the coefficient of x^i, so addition is
% bitxor and multiplication is the carry-less product followed by reduction
% modulo the field's polynomial. An element of GF(3^m) is the whole number
% c0 + 3*c1 + 9*c2 + ..., written as its digits high first.
%
% Several counts take a different road from the Python route, so that the two
% routes check each other rather than repeat each other. Where the Python
% route multiplies until 1 comes back, this one often reads an exponent from a
% table of logarithms and uses the rule that alpha^k has order n / gcd(k, n),
% and the primitive polynomials of each degree are found by stepping the
% powers of x for every candidate at once. A table indexed by a field element
% or an exponent is stored one place to the right, because Octave counts
% from 1.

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


% Whole numbers ----------------------------------------------------------------

function f = phi (n)
  f = sum (gcd (1:n, n) == 1);
end

function d = divisors (n)
  d = find (mod (n, 1:n) == 0);
end

function p = distinct_primes (n)
  p = unique (factor (n));
end

function k = order_mod (a, n)
  k = 1;
  v = mod (a, n);
  while (v ~= 1)
    v = mod (v * a, n);
    k = k + 1;
  end
end

function r = powmod_int (a, e, n)
  r = 1;
  for i = 1:e
    r = mod (r * a, n);
  end
end


% GF(2^m) on whole numbers -----------------------------------------------------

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
    if (bitand (b, 1))
      r = bitxor (r, a);
    end
    a = a * 2;
    b = floor (b / 2);
  end
end

function f = mod2 (f, g)
  dg = deg2 (g);
  df = deg2 (f);
  while (f > 0 && df >= dg)
    f = bitxor (f, g * 2 ^ (df - dg));
    df = deg2 (f);
  end
end

function r = mulmod (a, b, p)
  r = mod2 (clmul (a, b), p);
end

function r = powmod2 (a, e, p)
  % Square and multiply.
  r = 1;
  a = mod2 (a, p);
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mulmod (r, a, p);
    end
    a = mulmod (a, a, p);
    e = floor (e / 2);
  end
end

function s = bits (a, width)
  s = dec2bin (a, width);
end

function s = words (v, width)
  s = strjoin (arrayfun (@(x) dec2bin (x, width), v(:)', 'UniformOutput', false), ' ');
end

function a = times_alpha (a, p)
  % Multiply by x and reduce: one shift, then the modulus XORed in if the top bit fell out.
  a = a * 2;
  if (a >= 2 ^ deg2 (p))
    a = bitxor (a, p);
  end
end

function out = power_list (a, p)
  % a^0, a^1, ... up to the power just before 1 comes back.
  out = 1;
  v = a;
  while (v ~= 1)
    out(end + 1) = v;
    if (a == 2)
      v = times_alpha (v, p);
    else
      v = mulmod (v, a, p);
    end
    if (numel (out) > 2 ^ deg2 (p))
      error ('the powers never return to 1');
    end
  end
end

function [pw, lg, n] = field_logs (p)
  % pw(k + 1) = g^k for the smallest generator g, and lg(w + 1) = k.
  n = 2 ^ deg2 (p) - 1;
  g = 2;
  pw = power_list (g, p);
  while (numel (pw) ~= n)
    g = g + 1;
    pw = power_list (g, p);
  end
  lg = -ones (1, n + 1);
  lg(pw + 1) = 0:(n - 1);
end

function c = counts_by_order2 (p)
  % Elements of each order, one count per divisor of n, read from the logarithms.
  [~, ~, n] = field_logs (p);
  ords = n ./ gcd (0:(n - 1), n);
  c = arrayfun (@(d) sum (ords == d), divisors (n));
end

function ok = is_irreducible2 (p)
  m = deg2 (p);
  ok = m >= 1;
  h = floor (m / 2);
  for d = 2:(2 ^ (h + 1) - 1)
    dd = deg2 (d);
    if (dd >= 1 && dd <= h && mod2 (p, d) == 0)
      ok = false;
      return;
    end
  end
end

function ok = irreducible_all (f, m)
  % Trial division of every polynomial in the row f, all of degree m, at once.
  ok = true (size (f));
  h = floor (m / 2);
  for d = 2:(2 ^ (h + 1) - 1)
    dd = deg2 (d);
    if (dd < 1 || dd > h)
      continue;
    end
    r = f;
    for s = (m - dd):-1:0
      mask = bitand (r, 2 ^ (dd + s)) > 0;
      r(mask) = bitxor (r(mask), d * 2 ^ s);
    end
    ok = ok & (r ~= 0);
  end
end

function prim = primitive_all (m)
  % Every polynomial of degree m in which x has order exactly 2^m - 1, found
  % by stepping the powers of x for all candidates together.
  f = 2 ^ m:(2 ^ (m + 1) - 1);
  f = f(mod (f, 2) == 1);
  n = 2 ^ m - 1;
  a = 2 * ones (size (f));
  first = zeros (size (f));
  for s = 1:n
    hit = (a == 1) & (first == 0);
    first(hit) = s;
    a = a * 2;
    mask = a >= 2 ^ m;
    a(mask) = bitxor (a(mask), f(mask));
  end
  prim = f(first == n);
end

function out = gfpoly_mul (f, g, p)
  % Polynomials with coefficients in GF(2^m), constant term first.
  out = zeros (1, numel (f) + numel (g) - 1);
  for i = 1:numel (f)
    for j = 1:numel (g)
      out(i + j - 1) = bitxor (out(i + j - 1), mulmod (f(i), g(j), p));
    end
  end
end

function s = as_bits (c)
  s = sprintf ('%d', c(end:-1:1));
end

function r = eval2 (f, a, p)
  % A polynomial over GF(2), held as bits, evaluated at a by Horner's rule.
  r = 0;
  for i = deg2 (f):-1:0
    r = bitxor (mulmod (r, a, p), bitand (floor (f / 2 ^ i), 1));
  end
end

function [txt, orbs] = orbits (n, q)
  % Orbits of the exponents 0, ..., n - 1 under multiplication by q mod n.
  seen = false (1, n);
  orbs = {};
  for k = 0:(n - 1)
    if (~seen(k + 1))
      orb = [];
      j = k;
      while (~any (orb == j))
        orb(end + 1) = j;
        j = mod (q * j, n);
      end
      orbs{end + 1} = orb;
      seen(orb + 1) = true;
    end
  end
  txt = strjoin (cellfun (@jn, orbs, 'UniformOutput', false), ' | ');
end


% GF(3^m): c0 + 3*c1 + ..., with x^m = red ------------------------------------

function d = dig3 (a, m)
  d = mod (floor (a ./ 3 .^ (0:(m - 1))), 3);
end

function a = from3 (d)
  a = sum (d .* 3 .^ (0:(numel (d) - 1)));
end

function r = add3 (a, b, m)
  r = from3 (mod (dig3 (a, m) + dig3 (b, m), 3));
end

function r = scale3 (c, a, m)
  r = from3 (mod (c * dig3 (a, m), 3));
end

function r = times_x3 (a, red, m)
  d = dig3 (a, m);
  shifted = from3 ([0, d(1:(m - 1))]);
  r = add3 (shifted, scale3 (d(m), red, m), m);
end

function r = mul3 (a, b, red, m)
  % Horner on the digits of b, high first.
  r = 0;
  db = dig3 (b, m);
  for i = m:-1:1
    r = add3 (times_x3 (r, red, m), scale3 (db(i), a, m), m);
  end
end

function r = pow3 (a, e, red, m)
  r = 1;
  for i = 1:e
    r = mul3 (r, a, red, m);
  end
end

function s = word3 (a, m)
  d = dig3 (a, m);
  s = sprintf ('%d', d(end:-1:1));
end

function s = words3 (v, m)
  s = strjoin (arrayfun (@(x) word3 (x, m), v(:)', 'UniformOutput', false), ' ');
end

function out = power_list3 (a, red, m)
  out = 1;
  v = a;
  while (v ~= 1)
    out(end + 1) = v;
    v = mul3 (v, a, red, m);
    if (numel (out) > 3 ^ m)
      error ('the powers never return to 1');
    end
  end
end


% The fields of the chapter, as whole numbers:
%   11 = x^3 + x + 1          13 = x^3 + x^2 + 1          19 = x^4 + x + 1
%   37 = x^5 + x^2 + 1        67 = x^6 + x + 1
%   285 = 0x11D = x^8 + x^4 + x^3 + x^2 + 1
%   283 = 0x11B = x^8 + x^4 + x^3 + x + 1
%   4179 = 0x1053 = x^12 + x^6 + x^4 + x + 1
%   4105 = 0x1009 = x^12 + x^3 + 1
% and over GF(3), red = 7 stands for x^m = 2x + 1, which is x^2 + x + 2 for
% GF(9) and x^4 + x + 2 for GF(81).


% Checks -----------------------------------------------------------------------

function check_gf13 ()
  section ('Orders in a small prime field: GF(13)');
  pw = arrayfun (@(k) powmod_int (2, k, 13), 0:11);
  same ('powers of 2 modulo 13, exponents 0 to 11', jn (pw), '1 2 4 8 3 6 12 11 9 5 10 7');
  ords = arrayfun (@(a) order_mod (a, 13), 1:12);
  same ('orders of 1, 2, ..., 12 modulo 13', jn (ords), '1 12 3 6 4 12 12 4 3 6 12 2');
  require ('every order divides 12', all (mod (12, ords) == 0));
  same ('elements of order 1, 2, 3, 4, 6, 12', jn (arrayfun (@(d) sum (ords == d), divisors (12))), '1 1 2 2 2 4');
  same ('elements of order 12, the primitive elements', jn (find (ords == 12)), '2 6 7 11');
  k = 0:11;
  same ('exponents k with 2^k primitive', jn (k(arrayfun (@(v) order_mod (v, 13), pw) == 12)), '1 5 7 11');
  k = 1:11;
  same ('order of 2^k is 12 / gcd(k, 12), k = 1 to 11', jn (12 ./ gcd (k, 12)), ...
        jn (arrayfun (@(v) order_mod (v, 13), pw(k + 1))));
end

function check_two_groups ()
  section ('Two groups of eight');
  u = 1:14;
  units = u(gcd (u, 15) == 1);
  same ('units modulo 15', jn (units), '1 2 4 7 8 11 13 14');
  ords = arrayfun (@(x) order_mod (x, 15), units);
  same ('their orders under multiplication modulo 15', jn (ords), '1 4 2 4 4 2 4 2');
  same ('units of order 1, 2, 4, 8', jn (arrayfun (@(d) sum (ords == d), [1, 2, 4, 8])), '1 3 4 0');
  same ('solutions of u^2 = 1 modulo 15', jn (units(mod (units .^ 2, 15) == 1)), '1 4 11 14');
  pw = power_list3 (3, 7, 2);
  same ('powers of beta in GF(9), exponents 0 to 7', words3 (pw, 2), '01 10 21 22 02 20 12 11');
  ords9 = arrayfun (@(a) numel (power_list3 (a, 7, 2)), 1:8);
  same ('nonzero elements of GF(9) of order 1, 2, 4, 8', jn (arrayfun (@(d) sum (ords9 == d), [1, 2, 4, 8])), '1 1 2 4');
  sq = arrayfun (@(a) mul3 (a, a, 7, 2), 1:8);
  same ('solutions of b^2 = 1 in GF(9)', words3 (find (sq == 1), 2), '01 02');
  po = arrayfun (@(v) numel (power_list3 (v, 7, 2)), pw);
  k = 0:7;
  same ('exponents k with beta^k of order 8', jn (k(po == 8)), '1 3 5 7');
  same ('exponents k with beta^k of order 4', jn (k(po == 4)), '2 6');
end

function check_gauss ()
  section ('Euler''s function summed over the divisors');
  ds = divisors (12);
  same ('divisors of 12', jn (ds), '1 2 3 4 6 12');
  same ('phi of each divisor of 12', jn (arrayfun (@phi, ds)), '1 1 2 2 2 4');
  stated = {'12', '6', '4 8', '3 9', '2 10', '1 5 7 11'};
  k = 1:12;
  for i = 1:numel (ds)
    d = ds(i);
    same (sprintf ('numerators k of k/12 whose lowest terms have denominator %d', d), ...
          jn (k(12 ./ gcd (k, 12) == d)), stated{i});
  end
  sn ('sum of phi(d) over the divisors of 12', sum (arrayfun (@phi, ds)), 12);
  ok = true;
  for n = 1:300
    ok = ok && sum (arrayfun (@phi, divisors (n))) == n;
  end
  require ('sum of phi(d) over d dividing n is n, for n = 1 to 300', ok);
end

function check_cyclic ()
  section ('Elements of each order in GF(64) and GF(256)');
  require ('x^6 + x + 1 is irreducible', is_irreducible2 (67));
  same ('divisors of 63', jn (divisors (63)), '1 3 7 9 21 63');
  same ('GF(64): elements of order 1, 3, 7, 9, 21, 63', jn (counts_by_order2 (67)), '1 2 6 6 12 36');
  same ('phi of the same divisors', jn (arrayfun (@phi, divisors (63))), '1 2 6 6 12 36');
  require ('0x11D and 0x11B are both irreducible', is_irreducible2 (285) && is_irreducible2 (283));
  same ('divisors of 255', jn (divisors (255)), '1 3 5 15 17 51 85 255');
  c = counts_by_order2 (285);
  same ('GF(256) under 0x11D: elements of each order', jn (c), '1 2 4 8 16 32 64 128');
  same ('GF(256) under 0x11B: elements of each order', jn (counts_by_order2 (283)), '1 2 4 8 16 32 64 128');
  same ('phi of the same divisors', jn (arrayfun (@phi, divisors (255))), '1 2 4 8 16 32 64 128');
  sn ('primitive elements of GF(256)', c(end), 128);
end

function check_test ()
  section ('The prime-divisor test');
  r12 = distinct_primes (12);
  same ('prime factors of 12, and the test exponents 12/r', sprintf ('%s %s', jn (r12), jn (12 ./ r12)), '2 3 6 4');
  a = 1:12;
  a6 = arrayfun (@(x) powmod_int (x, 6, 13), a);
  a4 = arrayfun (@(x) powmod_int (x, 4, 13), a);
  same ('a^6 modulo 13, a = 1 to 12', jn (a6), '1 12 1 1 12 12 12 12 1 1 12 1');
  same ('a^4 modulo 13, a = 1 to 12', jn (a4), '1 3 3 9 1 9 9 1 9 3 3 1');
  pass = a6 ~= 1 & a4 ~= 1;
  same ('elements of GF(13) passing both tests', jn (a(pass)), '2 6 7 11');
  agree = isequal (pass, arrayfun (@(x) order_mod (x, 13), a) == 12);
  for p = [67, 285, 283]
    [~, ~, n] = field_logs (p);
    k = 0:(n - 1);
    is_prim = (n ./ gcd (k, n)) == n;
    test = true (1, n);
    for r = distinct_primes (n)
      test = test & mod (k * (n / r), n) ~= 0;
    end
    agree = agree && isequal (is_prim, test);
  end
  require ('the test agrees with the order on GF(13), GF(64), GF(256)', agree);
  r255 = distinct_primes (255);
  same ('prime factors of 255, and the test exponents 255/r', sprintf ('%s %s', jn (r255), jn (255 ./ r255)), '3 5 17 85 51 15');
  names = {'0x11D, element x', '0x11D, element x + 1', '0x11B, element x', '0x11B, element x + 1'};
  gs = [2, 3, 2, 3];
  ps = [285, 285, 283, 283];
  sw = {'11010110 00001010 00100110', '11010110 00000001 00111011', ...
        '10111101 00000001 00101111', '10111101 00001100 00110101'};
  so = [255, 51, 51, 255];
  for i = 1:4
    v = arrayfun (@(e) powmod2 (gs(i), e, ps(i)), [85, 51, 15]);
    same (sprintf ('%s: g^85, g^51, g^15', names{i}), words (v, 8), sw{i});
    sn (sprintf ('%s: order', names{i}), numel (power_list (gs(i), ps(i))), so(i));
  end
  same ('prime factors of 4095', jn (factor (4095)), '3 3 5 7 13');
  same ('test exponents 4095/r', jn (4095 ./ distinct_primes (4095)), '1365 819 585 315');
  require ('x^12 + x^3 + 1 is irreducible', is_irreducible2 (4105));
  e4 = [1365, 819, 585, 315];
  same ('x^12 + x^3 + 1: x^1365, x^819, x^585, x^315 equal to 1', ...
        jn (arrayfun (@(e) powmod2 (2, e, 4105) == 1, e4)), '0 0 1 1');
  sn ('x^12 + x^3 + 1: order of x', numel (power_list (2, 4105)), 45);
  same ('x^12 + x^6 + x^4 + x + 1: the same four tests', ...
        jn (arrayfun (@(e) powmod2 (2, e, 4179) == 1, e4)), '0 0 0 0');
  sn ('x^12 + x^6 + x^4 + x + 1: order of x', numel (power_list (2, 4179)), 4095);
end

function check_frobenius ()
  section ('The Frobenius map');
  same ('binomial coefficients C(5, k), k = 0 to 5', jn (arrayfun (@(k) nchoosek (5, k), 0:5)), '1 5 10 10 5 1');
  p = 19;
  [pw, lg] = field_logs (p);
  sq = arrayfun (@(a) mulmod (a, a, p), 0:15);
  same ('squares of alpha^k, k = 0 to 14, as exponents', jn (lg(sq(pw + 1) + 1)), '0 2 4 6 8 10 12 14 1 3 5 7 9 11 13');
  same ('(1 + alpha)^2 and 1 + alpha^2 in GF(16)', sprintf ('%s %s', bits (sq(4), 4), bits (bitxor (1, sq(3)), 4)), '0101 0101');
  add_ok = true;
  mul_ok = true;
  for a = 0:15
    for b = 0:15
      add_ok = add_ok && sq(bitxor (a, b) + 1) == bitxor (sq(a + 1), sq(b + 1));
      mul_ok = mul_ok && sq(mulmod (a, b, p) + 1) == mulmod (sq(a + 1), sq(b + 1), p);
    end
  end
  require ('squaring is additive on all 256 pairs of GF(16)', add_ok);
  require ('squaring is multiplicative on all 256 pairs', mul_ok);
  sn ('distinct squares in GF(16)', numel (unique (sq)), 16);
  e = 0:15;
  same ('elements of GF(16) with a^2 = a', words (e(sq == e), 4), '0000 0001');
  k = 1;
  f = sq;
  while (any (f ~= e))
    f = sq(f + 1);
    k = k + 1;
  end
  sn ('smallest k > 0 with sigma^k the identity on GF(16)', k, 4);
  sq2 = sq(sq + 1);
  same ('elements fixed by sigma^2', words (e(sq2 == e), 4), '0000 0001 0110 0111');
  fixed = e(sq2 == e & e > 0);
  same ('their exponents, zero left out', jn (sort (lg(fixed + 1))), '0 5 10');
  cube = arrayfun (@(a) mul3 (mul3 (a, a, 7, 2), a, 7, 2), 0:8);
  add_ok = true;
  mul_ok = true;
  for a = 0:8
    for b = 0:8
      add_ok = add_ok && cube(add3 (a, b, 2) + 1) == add3 (cube(a + 1), cube(b + 1), 2);
      mul_ok = mul_ok && cube(mul3 (a, b, 7, 2) + 1) == mul3 (cube(a + 1), cube(b + 1), 7, 2);
    end
  end
  require ('cubing is additive on all 81 pairs of GF(9)', add_ok);
  require ('cubing is multiplicative on all 81 pairs', mul_ok);
  e9 = 0:8;
  same ('elements of GF(9) with a^3 = a', words3 (e9(cube == e9), 2), '00 01 02');
end

function check_conjugates ()
  section ('Conjugates as orbits');
  [txt, orbs] = orbits (15, 2);
  same ('orbits of the exponents mod 15 under doubling', txt, '0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11');
  require ('the orbits are the ones the charts draw', isequal (orbs, {0, [1, 2, 4, 8], [3, 6, 12, 9], [5, 10], [7, 14, 13, 11]}));
  same ('orbit sizes', jn (cellfun (@numel, orbs)), '1 4 4 2 4');
  p = 19;
  [pw, ~, n] = field_logs (p);
  ords = cellfun (@(o) n ./ gcd (o, n), orbs, 'UniformOutput', false);
  require ('conjugates in GF(16) share an order', all (cellfun (@(o) numel (unique (o)) == 1, ords)));
  same ('order of the elements in each orbit', jn (cellfun (@(o) o(1), ords)), '1 15 5 3 15');
  same ('conjugates of alpha^3 as words', words (pw(orbs{3} + 1), 4), '1000 1100 1111 1010');
  txt9 = orbits (8, 3);
  same ('orbits of the exponents mod 8 under tripling', txt9, '0 | 1 3 | 2 6 | 4 | 5 7');
  prods = cell (1, numel (orbs));
  for i = 1:numel (orbs)
    pr = 1;
    for k = orbs{i}
      pr = gfpoly_mul (pr, [pw(k + 1), 1], p);
    end
    prods{i} = pr;
  end
  require ('every orbit product has coefficients 0 and 1 only', all (cellfun (@(c) all (c == 0 | c == 1), prods)));
  same ('orbit products as bits, high first', strjoin (cellfun (@as_bits, prods, 'UniformOutput', false), ' '), ...
        '11 10011 11111 111 11001');
  total = 1;
  for i = 1:numel (prods)
    total = gfpoly_mul (total, prods{i}, p);
  end
  same ('product of all five, as bits', as_bits (total), '1000000000000001');
end

function check_subfields ()
  section ('Subfields');
  p = 67;
  [pw, lg] = field_logs (p);
  names = {'GF(4)', 'GF(8)'};
  steps = [21, 9];
  se = {'0 21 42', '0 9 18 27 36 45 54'};
  sw = {'000001 111011 111010', '000001 011000 001111 001110 010110 011001 010111'};
  for i = 1:2
    ex = 0:steps(i):62;
    same (sprintf ('%s inside GF(64): exponents', names{i}), jn (ex), se{i});
    same (sprintf ('%s inside GF(64): words', names{i}), words (pw(ex + 1), 6), sw{i});
    members = [0, pw(ex + 1)];
    ok = true;
    for a = members
      for b = members
        ok = ok && any (members == bitxor (a, b)) && any (members == mulmod (a, b, p));
      end
    end
    require (sprintf ('%s inside GF(64) is closed under + and x', names{i}), ok);
  end
  e = 0:63;
  fourth = e(arrayfun (@(a) powmod2 (a, 4, p), e) == e);
  eighth = e(arrayfun (@(a) powmod2 (a, 8, p), e) == e);
  same ('elements of GF(64) with a^4 = a, and with a^8 = a', sprintf ('%d %d', numel (fourth), numel (eighth)), '4 8');
  require ('they are exactly GF(4) and GF(8) above', ...
           isequal (sort (lg(fourth(fourth > 0) + 1)), [0, 21, 42]) && isequal (sort (lg(eighth(eighth > 0) + 1)), 0:9:54));
  sn ('elements of GF(16) with a^7 = 1', sum (arrayfun (@(a) powmod2 (a, 7, 19) == 1, 1:15)), 1);
  ds = divisors (12);
  same ('subfield degrees of GF(4096), the divisors of 12', jn (ds), '1 2 3 4 6 12');
  same ('their sizes', jn (2 .^ ds), '2 4 8 16 64 4096');
  same ('exponent steps (4096 - 1) / (2^d - 1)', jn (4095 ./ (2 .^ ds - 1)), '4095 1365 585 273 65 1');
  pw12 = power_list (2, 4179);
  sn ('powers of x modulo x^12 + x^6 + x^4 + x + 1', numel (pw12), 4095);
  gf16 = [0, pw12(1 + (0:273:4094))];
  ok = true;
  for a = gf16
    for b = gf16
      ok = ok && any (gf16 == bitxor (a, b));
    end
  end
  require ('{0} and the powers alpha^(273k) are closed under +', ok);
  % alpha^k lies in GF(2^d) exactly when k (2^d - 1) is a multiple of 4095.
  k = 0:4094;
  hit = false (size (k));
  for d = ds(ds < 12)
    hit = hit | mod (k * (2 ^ d - 1), 4095) == 0;
  end
  in_proper = 1 + sum (hit);
  sn ('elements of GF(4096) in some proper subfield', in_proper, 76);
  sn ('nonzero elements in GF(16) or GF(64): 15 + 63 - 3', 15 + 63 - 3, 75);
  sn ('elements of GF(4096) in no proper subfield', 4096 - in_proper, 4020);
end

function check_uniqueness ()
  section ('Every finite field of a given size is the same');
  pr = 1;
  for a = 0:7
    pr = gfpoly_mul (pr, [a, 1], 11);
  end
  same ('product of (x - a) over GF(8), coefficients high first', jn (pr(end:-1:1)), '1 0 0 0 0 0 0 1 0');
  pr9 = 1;
  for a = 0:8
    neg = scale3 (2, a, 2);
    nw = zeros (1, numel (pr9) + 1);
    for i = 1:numel (pr9)
      nw(i + 1) = add3 (nw(i + 1), pr9(i), 2);
      nw(i) = add3 (nw(i), mul3 (pr9(i), neg, 7, 2), 2);
    end
    pr9 = nw;
  end
  same ('product of (x - a) over GF(9), coefficients high first', jn (pr9(end:-1:1)), '1 0 0 0 0 0 0 0 2 0');
  a_pw = power_list (2, 11);
  b_pw = power_list (2, 13);
  k = 0:6;
  same ('alpha^k in A = GF(2)[x]/(x^3 + x + 1), k = 0 to 6', words (a_pw, 3), '001 010 100 011 110 111 101');
  same ('beta^k in B = GF(2)[x]/(x^3 + x^2 + 1), k = 0 to 6', words (b_pw, 3), '001 010 100 101 111 011 110');
  same ('images beta^(3k mod 7), k = 0 to 6', words (b_pw(mod (3 * k, 7) + 1), 3), '001 101 110 100 011 010 111');
  good = [];
  for j = 0:6
    img = zeros (1, 8);
    img(a_pw + 1) = b_pw(mod (j * k, 7) + 1);
    ok = numel (unique (img)) == 8;
    for a = 0:7
      for b = 0:7
        ok = ok && img(bitxor (a, b) + 1) == bitxor (img(a + 1), img(b + 1)) ...
                && img(mulmod (a, b, 11) + 1) == mulmod (img(a + 1), img(b + 1), 13);
      end
    end
    if (ok)
      good(end + 1) = j;
    end
  end
  same ('exponents j for which alpha -> beta^j gives an isomorphism', jn (good), '3 5 6');
  rts = k(arrayfun (@(j) bitxor (bitxor (powmod2 (b_pw(j + 1), 3, 13), b_pw(j + 1)), 1) == 0, k));
  same ('roots of x^3 + x + 1 in B, as powers of beta', jn (rts), '3 5 6');
end

function check_primitive_polys ()
  section ('Counting primitive polynomials');
  sf = {'3', '7', '3 5', '31', '3 3 7', '127', '3 5 17', '7 73', '3 11 31'};
  for m = 2:10
    same (sprintf ('m = %d: prime factors of 2^m - 1 = %d', m, 2 ^ m - 1), jn (factor (2 ^ m - 1)), sf{m - 1});
  end
  sr = {'3 2 1 66.67', '7 6 2 85.71', '15 8 2 53.33', '31 30 6 96.77', '63 36 6 57.14', ...
        '127 126 18 99.21', '255 128 16 50.20', '511 432 48 84.54', '1023 600 60 58.65', ...
        '2047 1936 176 94.58', '4095 1728 144 42.20', '8191 8190 630 99.99', ...
        '16383 10584 756 64.60', '32767 27000 1800 82.40', '65535 32768 2048 50.00'};
  for m = 2:16
    n = 2 ^ m - 1;
    f = phi (n);
    require (sprintf ('m = %d: m divides phi(2^m - 1)', m), mod (f, m) == 0);
    h = floor ((20000 * f + n) / (2 * n));
    same (sprintf ('m = %d: 2^m - 1, phi, phi/m, primitive share in %%', m), ...
          sprintf ('%d %d %d %d.%02d', n, f, floor (f / m), floor (h / 100), mod (h, 100)), sr{m - 1});
  end
  sc = [1, 2, 2, 6, 6, 18, 16, 48, 60];
  for m = 2:10
    prim = primitive_all (m);
    require (sprintf ('degree %d: every polynomial found is irreducible', m), all (irreducible_all (prim, m)));
    sn (sprintf ('degree %d: primitive polynomials, by testing every one', m), numel (prim), sc(m - 1));
  end
  ms = 2:16;
  mers = ms(arrayfun (@(m) numel (factor (2 ^ m - 1)) == 1, ms));
  same ('m from 2 to 16 with 2^m - 1 prime', jn (mers), '2 3 5 7 13');
  si = {'1 1', '2 2', '3 2', '6 6', '9 6', '18 18', '30 16'};
  for m = 2:8
    f = 2 ^ m:(2 ^ (m + 1) - 1);
    irr = sum (irreducible_all (f, m));
    same (sprintf ('degree %d: irreducible, primitive', m), sprintf ('%d %d', irr, numel (primitive_all (m))), si{m - 1});
  end
end

function check_coding ()
  section ('What coding takes from this');
  same ('lengths 2^m - 1 for m = 3 to 8', jn (2 .^ (3:8) - 1), '7 15 31 63 127 255');
  same ('prime factors of 2047', jn (factor (2047)), '23 89');
  sn ('order of 2 modulo 23', order_mod (2, 23), 11);
  sn ('order of 3 modulo 11', order_mod (3, 11), 5);
  same ('3^5, and 3^5 - 1 factored', sprintf ('%d %s', 3 ^ 5, jn (factor (3 ^ 5 - 1))), '243 2 11 11');
  closure = [];
  todo = [1, 2, 3, 4];
  while (~isempty (todo))
    k = todo(end);
    todo(end) = [];
    if (~any (closure == k))
      closure(end + 1) = k;
      todo(end + 1) = mod (2 * k, 15);
    end
  end
  same ('exponents 1 to 4 closed under doubling mod 15', jn (sort (closure)), '1 2 3 4 6 8 9 12');
  g = clmul (19, 31);
  same ('(x^4 + x + 1)(x^4 + x^3 + x^2 + x + 1) as bits', bits (g, 9), '111010001');
  pw = power_list (2, 19);
  ok = true;
  for k = closure
    ok = ok && eval2 (g, pw(k + 1), 19) == 0;
  end
  require ('alpha^k is a root of it for every k in that set', ok);
  same ('its degree, and the dimension 15 minus the degree', sprintf ('%d %d', deg2 (g), 15 - deg2 (g)), '8 7');
end

function check_worked ()
  section ('Worked examples');
  sn ('16 = 2^4, so the one test exponent is', floor (16 / 2), 8);
  same ('2^8 modulo 17, and the order of 2', sprintf ('%d %d', powmod_int (2, 8, 17), order_mod (2, 17)), '1 8');
  same ('3^2, 3^4, 3^8 modulo 17', jn (arrayfun (@(e) powmod_int (3, e, 17), [2, 4, 8])), '9 13 16');
  a = 1:16;
  same ('primitive elements of GF(17)', jn (a(arrayfun (@(x) powmod_int (x, 8, 17), a) ~= 1)), '3 5 6 7 10 11 12 14');
  sn ('phi(16)', phi (16), 8);
  sn ('primitive elements of GF(32)', sum (arrayfun (@(x) numel (power_list (x, 37)) == 31, 1:31)), 30);
  pw81 = power_list3 (3, 7, 4);
  sn ('x^4 + x + 2 over GF(3): order of x', numel (pw81), 80);
  tens = pw81(1 + 10 * (0:7));
  same ('gamma^(10k), k = 0 to 7, as words', words3 (tens, 4), '0001 1121 2210 2211 0002 2212 1120 1122');
  gf9 = [0, tens];
  ok = true;
  for x = gf9
    for y = gf9
      ok = ok && any (gf9 == add3 (x, y, 4)) && any (gf9 == mul3 (x, y, 7, 4));
    end
  end
  require ('{0} and the gamma^(10k) are closed under + and x', ok);
  same ('gamma^40', word3 (pw81(41), 4), '0002');
  sn ('elements of GF(81) with a^9 = a', sum (arrayfun (@(x) pow3 (x, 9, 7, 4) == x, 0:80)), 9);
end

function check_exercises ()
  section ('Exercises');
  same ('22 factored, and the test exponents 22/r', sprintf ('%s %s', jn (factor (22)), jn (22 ./ distinct_primes (22))), '2 11 11 2');
  same ('5^11 and 5^2 modulo 23', sprintf ('%d %d', powmod_int (5, 11, 23), powmod_int (5, 2, 23)), '22 2');
  same ('order of 5 modulo 23, and phi(22)', sprintf ('%d %d', order_mod (5, 23), phi (22)), '22 10');
  same ('1023 factored, phi(1023), phi(1023)/10', ...
        sprintf ('%s %d %d', jn (factor (1023)), phi (1023), floor (phi (1023) / 10)), '3 11 31 600 60');
  ds = divisors (8);
  same ('subfield degrees and sizes inside GF(256)', sprintf ('%s %s', jn (ds), jn (2 .^ ds)), '1 2 4 8 2 4 16 256');
  sn ('elements of GF(256) with a^7 = 1 under 0x11D', sum (arrayfun (@(x) powmod2 (x, 7, 285) == 1, 1:255)), 1);
  pw = power_list (2, 19);
  k = 0:14;
  same ('exponents k with alpha^k of order 5 in GF(16)', jn (k(arrayfun (@(v) numel (power_list (v, 19)), pw) == 5)), '3 6 9 12');
  u = 1:20;
  units = u(gcd (u, 21) == 1);
  same ('solutions of u^2 = 1 modulo 21', jn (units(mod (units .^ 2, 21) == 1)), '1 8 13 20');
  same ('largest order of a unit modulo 21, and phi(21)', ...
        sprintf ('%d %d', max (arrayfun (@(x) order_mod (x, 21), units)), phi (21)), '6 12');
  same ('GF(128): primitive elements, primitive polynomials', sprintf ('%d %d', phi (127), floor (phi (127) / 7)), '126 18');
  b = 3;
  b3 = mul3 (mul3 (b, b, 7, 2), b, 7, 2);
  same ('beta^3, beta + beta^3, beta * beta^3 in GF(9)', ...
        sprintf ('%s %s %s', word3 (b3, 2), word3 (add3 (b, b3, 2), 2), word3 (mul3 (b, b3, 7, 2), 2)), '22 02 02');
  same ('(x - beta)(x - beta^3) over GF(3), coefficients high first', ...
        sprintf ('1 %d %d', scale3 (2, add3 (b, b3, 2), 2), mul3 (b, b3, 7, 2)), '1 1 2');
end


% Main -------------------------------------------------------------------------

printf ('Chapter 36: Primitive Elements and Field Structure\n');
check_gf13 ();
check_two_groups ();
check_gauss ();
check_cyclic ();
check_test ();
check_frobenius ();
check_conjugates ();
check_subfields ();
check_uniqueness ();
check_primitive_polys ();
check_coding ();
check_worked ();
check_exercises ();
printf ('\nAll chapter 36 numbers reproduced.\n');
