% Reproduce every number in chapter 38 of Error Correction Coding,
% "Irreducible Polynomials and Root Finding", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch38_irreducible_polynomials_and_root_finding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch38_irreducible_polynomials_and_root_finding.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. An element of GF(2^m) is a whole number below 2^m whose bit i is
% the coefficient of x^i, and a binary polynomial is held the same way and
% printed high power first, so 10011 is x^4 + x + 1. A polynomial over GF(3)
% or GF(5) is a row of coefficients, constant term first. Every whole number
% held in a double stays below 2^53, so a double holds it exactly. The few
% numbers that would not, such as 5^64 in the bounds on the count of
% irreducible polynomials, are held as rows of base-10^7 digits instead.
%
% Several results take a different road from the Python route, so that the two
% routes check each other rather than repeat each other. Products in GF(16)
% come from a table of logarithms rather than from shift and XOR. The Moebius
% function up to 1000 comes from a sieve over the primes, and its divisor sums
% from adding each value into the multiples of its argument. Square-free
% polynomials and the number of distinct irreducible factors come from
% sieves that mark multiples, where the Python route factors each polynomial by
% trial division, and the dimension of Berlekamp's null space is read from how
% many of the 2^n combinations of rows vanish rather than from a rank. Most of
% the exhaustive checks run on whole rows of polynomials at once, so a
% polynomial operation here acts on a row of numbers. A table indexed by a
% field element is stored one place to the right, because Octave counts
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

function s = words (v, w)
  s = strjoin (arrayfun (@(x) dec2bin (x, w), v(:)', 'UniformOutput', false), ' ');
end

function s = pbits (v)
  s = strjoin (arrayfun (@(x) dec2bin (x), v(:)', 'UniformOutput', false), ' ');
end


% Binary polynomials on whole numbers, a row at a time --------------------------

function d = deg2 (a)
  % Degree of each entry, with -1 for the zero polynomial.
  [~, e] = log2 (a);
  d = e - 1;
end

function [a, b] = expand2 (a, b)
  if (isscalar (a) && ~isscalar (b))
    a = a * ones (size (b));
  end
  if (isscalar (b) && ~isscalar (a))
    b = b * ones (size (a));
  end
end

function r = clmul (a, b)
  [a, b] = expand2 (a, b);
  r = zeros (size (a));
  while (any (b(:) > 0))
    m = mod (b, 2) == 1;
    r(m) = bitxor (r(m), a(m));
    a = a * 2;
    b = floor (b / 2);
  end
end

function r = mod2 (r, g)
  [r, g] = expand2 (r, g);
  dg = deg2 (g);
  dr = deg2 (r);
  m = dr >= dg & r > 0;
  while (any (m(:)))
    r(m) = bitxor (r(m), g(m) .* 2 .^ (dr(m) - dg(m)));
    dr = deg2 (r);
    m = dr >= dg & r > 0;
  end
end

function [q, r] = divmod2 (f, g)
  q = 0;
  r = f;
  dg = deg2 (g);
  while (r > 0 && deg2 (r) >= dg)
    s = deg2 (r) - dg;
    q = bitxor (q, 2 ^ s);
    r = bitxor (r, g * 2 ^ s);
  end
end

function a = gcd2 (a, b)
  [a, b] = expand2 (a, b);
  m = b ~= 0;
  while (any (m(:)))
    t = b(m);
    b(m) = mod2 (a(m), t);
    a(m) = t;
    m = b ~= 0;
  end
end

function r = mulmod (a, b, f)
  [a, b] = expand2 (a, b);
  [a, f] = expand2 (a, f);
  r = mod2 (clmul (a, b), f);
end

function r = powmod (a, e, f)
  [a, f] = expand2 (a, f);
  r = ones (size (a));
  a = mod2 (a, f);
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mulmod (r, a, f);
    end
    a = mulmod (a, a, f);
    e = floor (e / 2);
  end
end

function v = frob_x (f, i)
  % x^(2^i) modulo each f, by i squarings.
  v = mod2 (2 * ones (size (f)), f);
  for j = 1:i
    v = mulmod (v, v, f);
  end
end

function ord = x_orders (F)
  % The order of x modulo each f in a row of polynomials of one degree, none
  % of them divisible by x, by stepping the powers of x.
  n = deg2 (F(1));
  v = mod2 (2 * ones (size (F)), F);
  ord = zeros (size (F));
  ord(v == 1) = 1;
  k = 1;
  while (any (ord == 0))
    k = k + 1;
    v = v * 2;
    m = v >= 2 ^ n;
    v(m) = bitxor (v(m), F(m));
    ord(ord == 0 & v == 1) = k;
  end
end

function k = x_order_of (v, p)
  k = 1;
  w = v;
  while (w ~= 1)
    w = mulmod (w, v, p);
    k = k + 1;
  end
end

function s = trace2 (a, p)
  m = deg2 (p);
  s = zeros (size (a));
  v = a;
  for i = 1:m
    s = bitxor (s, v);
    v = mulmod (v, v, p);
  end
end

function s = half_trace (k, p)
  m = deg2 (p);
  s = zeros (size (k));
  v = k;
  for i = 0:floor ((m - 1) / 2)
    s = bitxor (s, v);
    v = powmod (v, 4, p);
  end
end

function d = derivative2 (f)
  % Over GF(2) the term i x^(i-1) survives only for odd i.
  d = bitand (floor (f / 2), sum (4 .^ (0:12)));
end

function L = log_table (p)
  % L(v) is the logarithm of the element v to the base alpha.
  m = deg2 (p);
  L = zeros (1, 2 ^ m - 1);
  v = 1;
  for k = 0:(2 ^ m - 2)
    L(v) = k;
    v = mulmod (v, 2, p);
  end
end

function s = ename (v, L)
  if (v == 0)
    s = '0';
  else
    s = sprintf ('a^%d', L(v));
  end
end

function s = enames (vals, L)
  if (isempty (vals))
    s = 'none';
    return;
  end
  key = -ones (size (vals));
  key(vals > 0) = L(vals(vals > 0));
  [~, idx] = sort (key);
  vals = vals(idx);
  s = strjoin (arrayfun (@(x) ename (x, L), vals(:)', 'UniformOutput', false), ' ');
end

function p = pfac (n)
  if (n < 2)
    p = [];
  else
    p = unique (factor (n));
  end
end

function d = divisors (n)
  d = find (mod (n, 1:n) == 0);
end

function u = mobius (n)
  f = factor (n);
  if (n == 1)
    u = 1;
  elseif (numel (unique (f)) < numel (f))
    u = 0;
  else
    u = (-1) ^ numel (f);
  end
end

function t = phi (n)
  t = n;
  for r = pfac (n)
    t = t / r * (r - 1);
  end
end

function N = count_irr (q, n)
  total = 0;
  for d = divisors (n)
    total = total + mobius (d) * q ^ (n / d);
  end
  N = total / n;
end

function s = fraction (n)
  s = sprintf ('%.4f', n * count_irr (2, n) / 2 ^ n);
end

function T = irr_table ()
  % T(f) says whether f is irreducible, for f = 1 to 2047, by trial division
  % run on the whole row at once.
  persistent TT
  if (isempty (TT))
    F = 1:2047;
    dF = deg2 (F);
    TT = dF >= 1;
    for d = 2:63
      m = TT & (deg2 (d) <= floor (dF / 2));
      TT(m) = mod2 (F(m), d) ~= 0;
    end
  end
  T = TT;
end

function F = irreducibles (n)
  T = irr_table ();
  F = 2 ^ n:(2 ^ (n + 1) - 1);
  F = F(T(F));
end

function ok = rabin2 (F)
  % Rabin's test on a row of polynomials of one degree n.
  n = deg2 (F(1));
  x = mod2 (2 * ones (size (F)), F);
  ok = frob_x (F, n) == x;
  for r = pfac (n)
    ok = ok & (gcd2 (F, bitxor (frob_x (F, n / r), x)) == 1);
  end
end

function ok = primitive_test2 (F)
  % The prime-divisor test on the class of x, for a row of irreducibles of one degree.
  n = deg2 (F(1));
  N = 2 ^ n - 1;
  ok = powmod (2, N, F) == 1;
  for r = pfac (N)
    ok = ok & (powmod (2, N / r, F) ~= 1);
  end
  ok = ok & mod (F, 2) == 1;
end

function out = factor2 (f)
  out = [];
  d = 2;
  while (deg2 (f) >= 1)
    if (deg2 (d) > floor (deg2 (f) / 2) && deg2 (d) >= 1)
      out(end + 1) = f;
      break;
    end
    while (mod2 (f, d) == 0 && deg2 (f) >= deg2 (d) && deg2 (d) >= 1)
      out(end + 1) = d;
      f = divmod2 (f, d);
    end
    d = d + 1;
  end
  out = sort (out);
end

function k = rank2 (rows)
  piv = zeros (1, 64);
  k = 0;
  for v = rows
    while (v > 0)
      h = deg2 (v) + 1;
      if (piv(h) == 0)
        piv(h) = v;
        k = k + 1;
        break;
      end
      v = bitxor (v, piv(h));
    end
  end
end

function B = berlekamp_rows (f)
  n = deg2 (f);
  B = zeros (1, n);
  for i = 0:n - 1
    B(i + 1) = bitxor (powmod (2, 2 * i, f), 2 ^ i);
  end
end


% GF(16) from x^4 + x + 1, by logarithms ------------------------------------------

function [E, L] = gf16 ()
  persistent EE LL
  if (isempty (EE))
    EE = zeros (1, 15);
    v = 1;
    for k = 0:14
      EE(k + 1) = v;
      v = v * 2;
      if (v >= 16)
        v = bitxor (v, 19);
      end
    end
    LL = zeros (1, 15);
    LL(EE) = 0:14;
  end
  E = EE;
  L = LL;
end

function v = a16 (k)
  E = gf16 ();
  v = E(mod (k, 15) + 1);
end

function c = mul16 (a, b)
  [E, L] = gf16 ();
  [a, b] = expand2 (a, b);
  c = zeros (size (a));
  m = a > 0 & b > 0;
  c(m) = E(mod (L(a(m)) + L(b(m)), 15) + 1);
end

function c = pow16 (a, e)
  [E, L] = gf16 ();
  c = zeros (size (a));
  if (e == 0)
    c(:) = 1;
    return;
  end
  m = a > 0;
  c(m) = E(mod (L(a(m)) * e, 15) + 1);
end

function c = inv16 (a)
  [E, L] = gf16 ();
  c = E(mod (-L(a), 15) + 1);
end

function r = eval16 (f, a)
  % A binary polynomial evaluated at an element of GF(16), by Horner's rule.
  r = 0;
  for i = deg2 (f):-1:0
    r = bitxor (mul16 (r, a), bitand (floor (f / 2 ^ i), 1));
  end
end

function r = eval2 (f, a, p)
  r = 0;
  for i = deg2 (f):-1:0
    r = bitxor (mulmod (r, a, p), bitand (floor (f / 2 ^ i), 1));
  end
end

function y = lin_L (y)
  y = bitxor (bitxor (pow16 (y, 4), mul16 (a16 (10), mul16 (y, y))), mul16 (a16 (5), y));
end

function c = root_product (roots)
  % The coefficients of the product of (y + r) over the roots, constant term first.
  c = 1;
  for r = roots
    nxt = zeros (1, numel (c) + 1);
    for i = 1:numel (c)
      nxt(i) = bitxor (nxt(i), mul16 (c(i), r));
      nxt(i + 1) = bitxor (nxt(i + 1), c(i));
    end
    c = nxt;
  end
end

function y = solve_quadratic16 (k)
  % The root of y^2 + y = k with its constant bit 0, by the chapter's XOR network.
  k0 = bitand (k, 1);
  k1 = bitand (floor (k / 2), 1);
  k2 = bitand (floor (k / 4), 1);
  y = bitxor (k1, k2) * 8 + k0 * 4 + bitxor (k0, k1) * 2;
end

function [s1, s3] = syndromes (pos)
  s1 = 0;
  s3 = 0;
  for i = pos
    s1 = bitxor (s1, a16 (i));
    s3 = bitxor (s3, a16 (3 * i));
  end
end

function [verdict, found] = bch_decode (pos)
  [~, L] = gf16 ();
  [s1, s3] = syndromes (pos);
  found = [];
  if (s1 == 0)
    if (s3 == 0)
      verdict = 'clean';
    else
      verdict = 'flag';
    end
    return;
  end
  k = bitxor (1, mul16 (s3, inv16 (pow16 (s1, 3))));
  if (trace2 (k, 19) ~= 0)
    verdict = 'flag';
    return;
  end
  y = solve_quadratic16 (k);
  xs = [mul16(s1, y), mul16(s1, bitxor (y, 1))];
  found = sort (L(xs(xs > 0)));
  verdict = 'fix';
end


% Big whole numbers as rows of base-10^7 digits, least significant first ---------

function c = bn_norm (c)
  B = 1e7;
  i = 1;
  while (i <= numel (c))
    if (c(i) >= B)
      carry = floor (c(i) / B);
      c(i) = c(i) - carry * B;
      if (i == numel (c))
        c(end + 1) = 0;
      end
      c(i + 1) = c(i + 1) + carry;
    end
    i = i + 1;
  end
  while (numel (c) > 1 && c(end) == 0)
    c(end) = [];
  end
end

function c = bn_add (a, b)
  n = max (numel (a), numel (b));
  c = bn_norm ([a, zeros(1, n - numel (a))] + [b, zeros(1, n - numel (b))]);
end

function s = bn_cmp (a, b)
  if (numel (a) ~= numel (b))
    s = sign (numel (a) - numel (b));
    return;
  end
  for i = numel (a):-1:1
    if (a(i) ~= b(i))
      s = sign (a(i) - b(i));
      return;
    end
  end
  s = 0;
end

function P = bn_powers (q, top)
  % P{k + 1} is q^k for k = 0 to top.
  P = cell (1, top + 1);
  P{1} = 1;
  for k = 1:top
    P{k + 1} = bn_norm (P{k} * q);
  end
end

function [pos, neg] = bn_moebius_sum (P, n)
  % The terms mu(d) q^(n/d) over the divisors d of n, added separately by sign.
  pos = 0;
  neg = 0;
  for d = divisors (n)
    u = mobius (d);
    if (u == 1)
      pos = bn_add (pos, P{n / d + 1});
    elseif (u == -1)
      neg = bn_add (neg, P{n / d + 1});
    end
  end
end


% Polynomials over GF(p) as rows, constant term first ------------------------------

function a = pp_trim (a)
  while (~isempty (a) && a(end) == 0)
    a(end) = [];
  end
end

function c = pp_add (a, b, p)
  n = max (numel (a), numel (b));
  c = pp_trim (mod ([a, zeros(1, n - numel (a))] + [b, zeros(1, n - numel (b))], p));
end

function c = pp_mul (a, b, p)
  if (isempty (a) || isempty (b))
    c = [];
  else
    c = pp_trim (mod (conv (a, b), p));
  end
end

function r = modpow (b, e, p)
  r = 1;
  for i = 1:e
    r = mod (r * b, p);
  end
end

function [q, a] = pp_divmod (a, b, p)
  a = pp_trim (a);
  b = pp_trim (b);
  inv = modpow (b(end), p - 2, p);
  q = zeros (1, max (numel (a) - numel (b) + 1, 1));
  while (numel (a) >= numel (b) && ~isempty (a))
    s = numel (a) - numel (b);
    c = mod (a(end) * inv, p);
    q(s + 1) = c;
    a(s + 1:end) = mod (a(s + 1:end) - c * b, p);
    a = pp_trim (a);
  end
  q = pp_trim (q);
end

function r = pp_rem (a, b, p)
  [~, r] = pp_divmod (a, b, p);
end

function a = pp_monic (a, p)
  a = mod (a * modpow (a(end), p - 2, p), p);
end

function a = pp_gcd (a, b, p)
  a = pp_trim (a);
  b = pp_trim (b);
  while (~isempty (b))
    r = pp_rem (a, b, p);
    a = b;
    b = r;
  end
  a = pp_monic (a, p);
end

function r = pp_powmod (base, e, f, p)
  r = 1;
  base = pp_rem (base, f, p);
  while (e > 0)
    if (mod (e, 2) == 1)
      r = pp_rem (pp_mul (r, base, p), f, p);
    end
    base = pp_rem (pp_mul (base, base, p), f, p);
    e = floor (e / 2);
  end
end

function r = pp_eval (a, x, p)
  r = 0;
  for i = numel (a):-1:1
    r = mod (r * x + a(i), p);
  end
end

function M = pp_all_monic (p, n)
  % Every monic polynomial of degree n, one per row, the constant term varying slowest.
  M = zeros (p ^ n, n + 1);
  for idx = 0:p ^ n - 1
    t = idx;
    for j = n:-1:1
      M(idx + 1, j) = mod (t, p);
      t = floor (t / p);
    end
    M(idx + 1, n + 1) = 1;
  end
end

function ok = pp_irreducible (f, p)
  n = numel (f) - 1;
  ok = n >= 1;
  for d = 1:floor (n / 2)
    G = pp_all_monic (p, d);
    for j = 1:rows (G)
      if (isempty (pp_rem (f, G(j, :), p)))
        ok = false;
        return;
      end
    end
  end
end

function k = pp_x_order (f, p)
  k = 1;
  v = pp_rem ([0, 1], f, p);
  while (~isequal (v, 1))
    v = pp_rem (pp_mul (v, [0, 1], p), f, p);
    k = k + 1;
  end
end

function s = pp_str (a)
  terms = {};
  for k = numel (a) - 1:-1:0
    c = a(k + 1);
    if (c == 0)
      continue;
    end
    if (k == 0)
      mono = '';
    elseif (k == 1)
      mono = 'x';
    else
      mono = sprintf ('x^%d', k);
    end
    if (c ~= 1 || k == 0)
      coef = sprintf ('%d', c);
    else
      coef = '';
    end
    terms{end + 1} = [coef, mono];
  end
  if (isempty (terms))
    s = '0';
  else
    s = strjoin (terms, ' + ');
  end
end


% The checks, in the order of the chapter ----------------------------------------

function check_opening ()
  [~, L] = gf16 ();
  section ('The factors of x^16 - x');
  T = irr_table ();
  F = 2:31;
  F = F(T(F) & ismember (deg2 (F), [1, 2, 4]));
  same ('monic irreducibles of degree 1, 2 and 4', pbits (F), '10 11 111 10011 11001 11111');
  prod_ = 1;
  for f = F
    prod_ = clmul (prod_, f);
  end
  same ('their product', pbits (prod_), pbits (2 ^ 16 + 2));
  sn ('16 = 1*2 + 2*1 + 4*3', sum (deg2 (F)), 16);
  labels = {'roots of x', 'roots of x + 1', 'roots of x^2 + x + 1', 'roots of x^4 + x + 1', ...
            'roots of x^4 + x^3 + 1', 'roots of x^4 + x^3 + x^2 + x + 1'};
  stated = {'0', 'a^0', 'a^5 a^10', 'a^1 a^2 a^4 a^8', 'a^7 a^11 a^13 a^14', 'a^3 a^6 a^9 a^12'};
  for j = 1:6
    roots = [];
    for v = 0:15
      if (eval16 (F(j), v) == 0)
        roots(end + 1) = v;
      end
    end
    same (labels{j}, enames (roots, L), stated{j});
  end
end

function check_counting ()
  section ('Counting irreducible polynomials');
  same ('2^4 - 1 mod 2^2 - 1, and mod 2^3 - 1', jn ([mod(15, 3), mod(15, 7)]), '0 1');
  total = 0;
  for d = divisors (6)
    total = total + d * count_irr (2, d);
  end
  sn ('degree sum for n = 6: 1*2 + 2*1 + 3*2 + 6*9', total, 64);
  same ('mu(1) to mu(12)', jn (arrayfun (@mobius, 1:12)), '1 -1 -1 0 -1 1 -1 0 0 1 -1 0');
  same ('mu over the divisors 1 2 3 4 6 12 of 12', jn (arrayfun (@mobius, divisors (12))), '1 -1 -1 0 1 0');
  mu = ones (1, 1000);
  for p = primes (1000)
    mu(p:p:end) = -mu(p:p:end);
    mu(p ^ 2:p ^ 2:end) = 0;
  end
  S = zeros (1, 1000);
  for d = 1:1000
    S(d:d:end) = S(d:d:end) + mu(d);
  end
  require ('sum of mu(d) over d | n is 0 for n = 2 to 1000', all (S(2:end) == 0) && S(1) == 1);
  d6 = divisors (6);
  same ('N_2(6) terms, d = 1 2 3 6', jn (arrayfun (@mobius, d6) .* 2 .^ (6 ./ d6)), '64 -8 -4 2');
  sn ('N_2(6)', count_irr (2, 6), 9);
  d12 = divisors (12);
  sn ('N_2(12) numerator', sum (arrayfun (@mobius, d12) .* 2 .^ (12 ./ d12)), 4020);
  sn ('N_2(12)', count_irr (2, 12), 335);
  same ('N_2(n), n = 1 to 16', jn (arrayfun (@(n) count_irr (2, n), 1:16)), ...
        '2 1 2 3 6 9 18 30 56 99 186 335 630 1161 2182 4080');
  ok = true;
  for n = 1:10
    ok = ok && numel (irreducibles (n)) == count_irr (2, n);
  end
  require ('N_2(n) by trial division agrees for n = 1 to 10', ok);
  same ('n N_2(n) / 2^n, n = 1 to 8', strjoin (arrayfun (@fraction, 1:8, 'UniformOutput', false), ' '), ...
        '1.0000 0.5000 0.7500 0.7500 0.9375 0.8438 0.9844 0.9375');
  same ('n N_2(n) / 2^n, n = 9 to 16', strjoin (arrayfun (@fraction, 9:16, 'UniformOutput', false), ' '), ...
        '0.9844 0.9668 0.9990 0.9814 0.9998 0.9921 0.9988 0.9961');
  prim = arrayfun (@(n) phi (2 ^ n - 1) / n, 1:16);
  same ('primitive, phi(2^n - 1)/n, n = 1 to 16', jn (prim), '1 1 2 2 6 6 18 16 48 60 176 144 630 756 1800 2048');
  ok = true;
  for n = 1:10
    F = irreducibles (n);
    F = F(mod (F, 2) == 1);
    ok = ok && sum (x_orders (F) == 2 ^ n - 1) == prim(n);
  end
  require ('primitive counts by stepping powers of x agree for n = 1 to 10', ok);
  same ('N_3(n), n = 1 to 6', jn (arrayfun (@(n) count_irr (3, n), 1:6)), '3 3 8 18 48 116');
  ok = true;
  for q = [2, 3, 5]
    P = bn_powers (q, 64);
    for n = 1:64
      [pos, neg] = bn_moebius_sum (P, n);
      h = floor (n / 2) + 1;
      ok = ok && bn_cmp (bn_add (P{n + 1}, neg), bn_add (pos, P{h + 1})) < 0 ...
              && bn_cmp (pos, bn_add (P{n + 1}, neg)) <= 0;
    end
  end
  require ('q^n - q^(n//2 + 1) < n N_q(n) <= q^n, q = 2 3 5, n = 1 to 64', ok);
  same ('lower bound and value at n = 16', sprintf ('%.4f %s', 1 - 2 ^ (8 + 1 - 16), fraction (16)), ...
        '0.9922 0.9961');
  d64 = divisors (64);
  same ('divisors of 64 with mu nonzero', jn (d64(arrayfun (@mobius, d64) ~= 0)), '1 2');
  P = bn_powers (2, 64);
  [pos, neg] = bn_moebius_sum (P, 64);
  require ('64 N_2(64) = 2^64 - 2^32', bn_cmp (bn_add (pos, P{33}), bn_add (P{65}, neg)) == 0);
  same ('Mersenne m = 7: (2^7 - 2)/7 and phi(127)/7', sprintf ('%d %d', (2 ^ 7 - 2) / 7, phi (127) / 7), '18 18');
  same ('Mersenne m = 13: (2^13 - 2)/13 and phi(8191)/13', ...
        sprintf ('%d %d', (2 ^ 13 - 2) / 13, phi (8191) / 13), '630 630');
  same ('10 N_2(10) / 1024', sprintf ('%.3f', 10 * count_irr (2, 10) / 1024), '0.967');
  sn ('trial divisors for degree 8: irreducibles of degree <= 4', sum (arrayfun (@(d) count_irr (2, d), 1:4)), 8);
  sn ('trial divisors for degree 64: degree <= 32', sum (arrayfun (@(d) count_irr (2, d), 1:32)), 277737797);
end

function check_irreducibility ()
  section ('Rabin''s test on x^8 + x^4 + x^3 + x + 1');
  AES = 283;
  same ('x^(2^i) mod f, i = 0 to 8', pbits (arrayfun (@(i) frob_x (AES, i), 0:8)), ...
        '10 100 10000 11011 1011110 11100100 1001101 11111010 10');
  r = bitxor (frob_x (AES, 4), 2);
  same ('x^16 - x mod f', pbits (r), '1011100');
  chain = {};
  a = AES;
  b = r;
  while (b > 0)
    [q, rem_] = divmod2 (a, b);
    chain{end + 1} = sprintf ('%s:%s', dec2bin (q), dec2bin (rem_));
    a = b;
    b = rem_;
  end
  same ('Euclid quotients and remainders', strjoin (chain, ' '), '101:110111 11:101 1110:1 101:0');
  sn ('gcd(f, x^16 - x)', gcd2 (AES, r), 1);
  T = irr_table ();
  ok = true;
  for n = 1:10
    F = 2 ^ n:(2 ^ (n + 1) - 1);
    ok = ok && isequal (rabin2 (F), T(F));
  end
  require ('Rabin''s test agrees with trial division, every degree 1 to 10', ok);
end

function check_primitivity ()
  section ('Testing primitivity');
  AES = 283;
  RS8 = 285;
  same ('prime factors of 255, test exponents', sprintf ('%s | %s', jn (pfac (255)), jn (255 ./ pfac (255))), ...
        '3 5 17 | 85 51 15');
  E3 = [85, 51, 15];
  same ('x^85, x^51, x^15 mod x^8 + x^4 + x^3 + x + 1', words (arrayfun (@(e) powmod (2, e, AES), E3), 8), ...
        '10111101 00000001 00101111');
  sn ('order of x mod 100011011', x_orders (AES), 51);
  sn ('order of x + 1 mod 100011011', x_order_of (3, AES), 255);
  same ('x^85, x^51, x^15 mod x^8 + x^4 + x^3 + x^2 + 1', words (arrayfun (@(e) powmod (2, e, RS8), E3), 8), ...
        '11010110 00001010 00100110');
  sn ('order of x mod 100011101', x_orders (RS8), 255);
  ord = x_orders (irreducibles (8));
  u = unique (ord);
  tally = arrayfun (@(e) sprintf ('%d:%d', e, sum (ord == e)), u, 'UniformOutput', false);
  same ('degree-8 irreducibles by order of x', strjoin (tally, ' '), '17:2 51:4 85:8 255:16');
  E4 = [17, 51, 85, 255];
  same ('phi(e)/8 for e = 17 51 85 255', jn (arrayfun (@phi, E4) / 8), '2 4 8 16');
  same ('sum of phi(e), and 256 - 16', sprintf ('%d %d', sum (arrayfun (@phi, E4)), 256 - 16), '240 240');
  d255 = divisors (255);
  same ('divisors of 255 that do not divide 15', jn (d255(mod (15, d255) ~= 0)), '17 51 85 255');
  ok = true;
  for n = 1:10
    F = irreducibles (n);
    F = F(mod (F, 2) == 1);
    ok = ok && isequal (primitive_test2 (F), x_orders (F) == 2 ^ n - 1);
  end
  require ('prime-divisor test agrees with the order of x, every irreducible to degree 10', ok);
end

function check_linearized ()
  [~, L] = gf16 ();
  section ('A linearized polynomial over GF(16)');
  same ('L(1), L(a), L(a^2), L(a^3)', words (lin_L ([1, 2, 4, 8]), 4), '0000 0000 0111 1000');
  same ('L(a^2) and L(a^3) as powers', sprintf ('%s %s', ename (lin_L (4), L), ename (lin_L (8), L)), 'a^10 a^3');
  [U, V] = meshgrid (0:15, 0:15);
  require ('L(u + v) = L(u) + L(v) for all u, v', all (lin_L (bitxor (U(:), V(:))) == ...
                                                       bitxor (lin_L (U(:)), lin_L (V(:)))));
  img = lin_L (0:15);
  heads = unique (img);
  key = -ones (size (heads));
  key(heads > 0) = L(heads(heads > 0));
  [~, idx] = sort (key);
  heads = heads(idx);
  kernel = find (img == 0) - 1;
  same ('kernel', enames (kernel, L), '0 a^0 a^1 a^4');
  same ('image', enames (heads, L), '0 a^3 a^10 a^12');
  s = bitxor (a16 (10), a16 (3));
  same ('a^10 + a^3', sprintf ('%s %s', dec2bin (s, 4), ename (s, L)), '1111 a^12');
  same ('roots of L(y) = a^10', enames (find (img == a16 (10)) - 1, L), 'a^2 a^5 a^8 a^10');
  same ('a^2 plus each kernel element', enames (bitxor (a16 (2), kernel), L), 'a^2 a^5 a^8 a^10');
  same ('roots of L(y) = a', enames (find (img == a16 (1)) - 1, L), 'none');
  same ('fiber sizes', jn (arrayfun (@(v) sum (img == v), heads)), '4 4 4 4');
  c = root_product ([0, 1, a16(1), a16(4)]);
  same ('y(y + 1)(y + a)(y + a^4), coefficients of y^0 to y^4', ...
        strjoin (arrayfun (@(v) ename (v, L), c, 'UniformOutput', false), ' '), '0 a^5 a^10 0 a^0');
  Y = 0:15;
  same ('roots of y^4 + y', enames (Y(bitxor (pow16 (Y, 4), Y) == 0), L), '0 a^0 a^5 a^10');
end

function check_roots ()
  [~, L] = gf16 ();
  section ('Finding roots');
  f = 49;
  same ('gcd(x^5 + x^4 + 1, x^16 - x)', pbits (gcd2 (f, bitxor (frob_x (f, 4), 2))), '111');
  same ('gcd(x^5 + x^4 + 1, x^8 - x)', pbits (gcd2 (f, bitxor (frob_x (f, 3), 2))), '1011');
  roots = [];
  for v = 0:15
    if (eval16 (f, v) == 0)
      roots(end + 1) = v;
    end
  end
  same ('its roots in GF(16)', enames (roots, L), 'a^5 a^10');
  lam = [1, a16(12), a16(13)];
  same ('Lambda = (1 + a^3 x)(1 + a^10 x), coefficients', ...
        strjoin (arrayfun (@(v) ename (v, L), lam, 'UniformOutput', false), ' '), 'a^0 a^12 a^13');
  require ('Lambda is that product', isequal (lam, [1, bitxor(a16 (3), a16 (10)), a16(13)]));
  r1 = lam(2);
  r2 = lam(3);
  R = zeros (15, 3);
  for i = 0:14
    R(i + 1, :) = [r1, r2, bitxor(1, bitxor (r1, r2))];
    r1 = mul16 (r1, a16 (14));
    r2 = mul16 (r2, a16 (13));
  end
  same ('Lambda(a^-i), i = 0 to 7', words (R(1:8, 3), 4), '0011 0001 1100 0000 0010 0010 1111 1110');
  same ('Lambda(a^-i), i = 8 to 14', words (R(9:15, 3), 4), '1101 1110 0000 1111 0011 1100 1101');
  same ('positions where the sum is zero', jn (find (R(:, 3) == 0) - 1), '3 10');
  regs = arrayfun (@(i) sprintf ('%s,%s', dec2bin (R(i, 1), 4), dec2bin (R(i, 2), 4)), 1:4, 'UniformOutput', false);
  same ('registers at i = 0 to 3', strjoin (regs, ' '), '1111,1101 1110,1110 0111,1010 1010,1011');
  I = 0:14;
  direct = bitxor (1, bitxor (mul16 (lam(2), a16 (-I)), mul16 (lam(3), a16 (-2 * I))));
  require ('each sum equals Lambda evaluated directly', isequal (direct, R(:, 3)'));
  same ('register factors a^-1 and a^-2', sprintf ('%s %s', ename (a16 (-1), L), ename (a16 (-2), L)), 'a^14 a^13');
  sn ('constant multiplications, RS(255, 239) with t = 8', 255 * 8, 2040);
end

function check_berlekamp ()
  section ('Berlekamp''s algorithm on x^5 + x^4 + 1');
  f = 49;
  same ('x^5, x^6, x^7, x^8 mod f', pbits (arrayfun (@(e) powmod (2, e, f), 5:8)), '10001 10011 10111 11111');
  Q = arrayfun (@(i) powmod (2, 2 * i, f), 0:4);
  rowstr = @(V) strjoin (arrayfun (@(v) fliplr (dec2bin (v, 5)), V, 'UniformOutput', false), ' ');
  same ('rows of Q, constant term first', rowstr (Q), '10000 00100 00001 11001 11111');
  B = berlekamp_rows (f);
  same ('rows of Q - I', rowstr (B), '00000 01100 00101 11011 11110');
  same ('rank of Q - I, and k = 5 - rank', sprintf ('%d %d', rank2 (B), 5 - rank2 (B)), '3 2');
  ns = [];
  for g = 1:31
    s = 0;
    for i = 0:4
      if (bitand (g, 2 ^ i))
        s = bitxor (s, B(i + 1));
      end
    end
    if (s == 0)
      ns(end + 1) = g;
    end
  end
  same ('nonzero members of the null space', pbits (ns), '1 11100 11101');
  g = 28;
  require ('g^2 = g mod f for g = x^4 + x^3 + x^2', mulmod (g, g, f) == g);
  same ('gcd(f, g) and gcd(f, g + 1)', sprintf ('%s %s', pbits (gcd2 (f, g)), pbits (gcd2 (f, bitxor (g, 1)))), ...
        '111 1011');
  same ('their product', pbits (clmul (7, 11)), '110001');
  B2 = berlekamp_rows (391);
  sn ('nullity for x^8 + x^7 + x^2 + x + 1', numel (B2) - rank2 (B2), 1);
  T = irr_table ();
  require ('x^8 + x^7 + x^2 + x + 1 is irreducible by trial division', T(391));
  same ('derivative of x^5 + x^4 + 1 and its gcd with f', ...
        sprintf ('%s %s', pbits (derivative2 (f)), pbits (gcd2 (f, derivative2 (f)))), '10000 1');
  same ('x^4 + 1: derivative, nullity, factors', ...
        sprintf ('%d %d %s', derivative2 (17), 4 - rank2 (berlekamp_rows (17)), pbits (factor2 (17))), ...
        '0 1 11 11 11 11');
  % Sieves: a polynomial below 2^11 is not square-free when the square of an
  % irreducible divides it, and cnt(h) counts the distinct irreducible factors.
  H = 1:2047;
  notsf = false (1, 2047);
  cnt = zeros (1, 2047);
  for g = find (T(1:511))
    dg = deg2 (g);
    b = 1:(2 ^ (9 - dg) - 1);
    cnt(clmul (g, b)) = cnt(clmul (g, b)) + 1;
    if (2 * dg <= 10)
      b = 1:(2 ^ (11 - 2 * dg) - 1);
      notsf(clmul (clmul (g, g), b)) = true;
    end
  end
  hs = H(2:end);
  ok_sf = isequal (~notsf(hs), gcd2 (hs, derivative2 (hs)) == 1);
  require ('square-free exactly when gcd(f, f'') = 1, degree 1 to 10', ok_sf);
  ok_k = true;
  for n = 1:8
    Hn = 2 ^ n:(2 ^ (n + 1) - 1);
    Hn = Hn(~notsf(Hn))';
    R = zeros (numel (Hn), n);
    v = ones (size (Hn));
    for i = 1:n
      R(:, i) = bitxor (v, 2 ^ (i - 1));
      for twice = 1:2
        v = v * 2;
        m = v >= 2 ^ n;
        v(m) = bitxor (v(m), Hn(m));
      end
    end
    S = zeros (numel (Hn), 2 ^ n);
    for g = 1:2 ^ n - 1
      low = find (bitand (g, 2 .^ (0:n - 1)), 1);
      S(:, g + 1) = bitxor (S(:, g - 2 ^ (low - 1) + 1), R(:, low));
    end
    ok_k = ok_k && isequal (log2 (sum (S == 0, 2)), cnt(Hn)');
  end
  require ('nullity of Q - I = number of factors, square-free, degree <= 8', ok_k);
end

function check_cz ()
  section ('Distinct degrees and the trace split');
  f = 127;
  same ('gcd(f, x^2 - x), gcd(f, x^4 - x), gcd(f, x^8 - x)', ...
        pbits (arrayfun (@(d) gcd2 (f, bitxor (frob_x (f, d), 2)), 1:3)), '1 1 1111111');
  same ('factors of f', pbits (factor2 (f)), '1011 1101');
  T = mod2 (bitxor (bitxor (2, 4), 16), f);
  same ('T = x + x^2 + x^4', pbits (T), '10110');
  same ('gcd(f, T) and gcd(f, T + 1)', sprintf ('%s %s', pbits (gcd2 (f, T)), pbits (gcd2 (f, bitxor (T, 1)))), ...
        '1011 1101');
  h = 0:63;
  tr = bitxor (bitxor (h, mulmod (h, h, f)), powmod (h, 4, f));
  g = gcd2 (f, tr);
  sn ('residues h whose trace splits f, of 64', sum (g ~= 1 & g ~= f), 32);
  L8 = log_table (11);
  r = [];
  for v = 1:7
    if (eval2 (13, v, 11) == 0)
      r(end + 1) = v;
    end
  end
  [~, j] = min (L8(r));
  same ('traces of the roots of 1011 and 1101 in GF(8)', sprintf ('%d %d', trace2 (2, 11), trace2 (r(j), 11)), '0 1');
  section ('Cantor and Zassenhaus over GF(5)');
  p = 5;
  F = [1, 0, 1];
  X = 0:4;
  same ('roots of x^2 + 1', jn (X(arrayfun (@(x) pp_eval (F, x, p), X) == 0)), '2 3');
  sq = pp_powmod ([1, 1], 2, F, p);
  same ('(x + 1)^2 mod x^2 + 1', pp_str (sq), '2x');
  g = pp_gcd (F, pp_add (sq, p - 1, p), p);
  same ('gcd(x^2 + 1, 2x - 1), that is x - 3', pp_str (g), 'x + 2');
  h3 = pp_eval ([1, 1], 3, p);
  h2 = pp_eval ([1, 1], 2, p);
  same ('h(3), h(3)^2 and h(2), h(2)^2', sprintf ('%d %d %d %d', h3, mod (h3 * h3, p), h2, mod (h2 * h2, p)), ...
        '4 1 3 4');
  same ('squares in GF(5) and a^2 for a = 1 2 3 4', sprintf ('%s | %s', jn (unique (mod ((1:4) .^ 2, 5))), ...
        jn (mod ((1:4) .^ 2, 5))), '1 4 | 1 4 4 1');
end

function check_quadratics ()
  [~, L] = gf16 ();
  section ('Quadratics in GF(16)');
  same ('Tr(1), Tr(a), Tr(a^2), Tr(a^3)', jn (trace2 ([1, 2, 4, 8], 19)), '0 0 0 1');
  C = 0:15;
  require ('Tr(c) is the bit of a^3, every c', isequal (trace2 (C, 19), floor (C / 8)));
  S = bitxor (mul16 (C, C), C);
  same ('y^2 + y = 1', enames (C(S == 1), L), 'a^5 a^10');
  same ('y^2 + y = a', enames (C(S == a16 (1)), L), 'a^7 a^9');
  same ('y^2 + y = a^2', enames (C(S == a16 (2)), L), 'a^3 a^14');
  same ('y^2 + y = a^3', enames (C(S == a16 (3)), L), 'none');
  same ('size of the image of y^2 + y, and of the kernel of Tr', ...
        sprintf ('%d %d', numel (unique (S)), sum (trace2 (C, 19) == 0)), '8 8');
  ok = true;
  for p = [11, 19, 37, 131]
    K = 0:2 ^ deg2 (p) - 1;
    ok = ok && isequal (unique (bitxor (mulmod (K, K, p), K)), K(trace2 (K, p) == 0));
  end
  require ('image of y^2 + y = kernel of Tr in GF(8), GF(16), GF(32), GF(128)', ok);
  same ('solver columns for k = 1, a, a^2, a^3', words (solve_quadratic16 ([1, 2, 4, 8]), 4), '0110 1010 1000 0000');
  K0 = C(trace2 (C, 19) == 0);
  Y = solve_quadratic16 (K0);
  require ('solver output solves y^2 + y = k for all 8 trace-zero k', isequal (bitxor (mul16 (Y, Y), Y), K0));
  y = solve_quadratic16 (3);
  same ('k = 0011: y and y + 1', sprintf ('%s %s %s', dec2bin (y, 4), enames (y, L), enames (bitxor (y, 1), L)), ...
        '1100 a^6 a^13');
  same ('a^12 + a^6', dec2bin (bitxor (a16 (12), a16 (6)), 4), '0011');
  same ('square root of a^3, as (a^3)^8', ename (pow16 (a16 (3), 8), L), 'a^9');
  [A, B, Cc, X] = ndgrid (1:15, 1:15, 0:15, 0:15);
  vals = bitxor (bitxor (mul16 (A, mul16 (X, X)), mul16 (B, X)), Cc);
  nroots = sum (vals == 0, 4);
  A3 = A(:, :, :, 1);
  B3 = B(:, :, :, 1);
  C3 = Cc(:, :, :, 1);
  k = mul16 (mul16 (A3, C3), inv16 (mul16 (B3, B3)));
  require ('ax^2 + bx + c has 2 roots when Tr(ac/b^2) = 0, else 0', isequal (nroots, 2 * (trace2 (k, 19) == 0)));
  section ('The half-trace');
  for p = [11, 37, 131]
    K = 0:2 ^ deg2 (p) - 1;
    Hk = half_trace (K, p);
    require (sprintf ('H^2 + H = Tr(k) + k for every k in GF(%d)', 2 ^ deg2 (p)), ...
             isequal (bitxor (mulmod (Hk, Hk, p), Hk), bitxor (trace2 (K, p), K)));
  end
  L8 = log_table (11);
  same ('GF(8): H(1), Tr(1)', sprintf ('%s %d', dec2bin (half_trace (1, 11), 3), trace2 (1, 11)), '000 1');
  same ('GF(8): H(a), Tr(a)', sprintf ('%s %d', ename (half_trace (2, 11), L8), trace2 (2, 11)), 'a^2 0');
  same ('GF(8): H(a^2)', sprintf ('%s %s', dec2bin (half_trace (4, 11), 3), ename (half_trace (4, 11), L8)), '110 a^4');
  sn ('GF(8): Tr(a^3)', trace2 (powmod (2, 3, 11), 11), 1);
end

function check_coding ()
  [~, L] = gf16 ();
  section ('Two errors in the length-15 BCH code');
  [s1, s3] = syndromes ([3, 10]);
  same ('S1, S3 for errors at 3 and 10', sprintf ('%s %s', dec2bin (s1, 4), dec2bin (s3, 4)), '1111 1011');
  same ('as powers', sprintf ('%s %s', ename (s1, L), ename (s3, L)), 'a^12 a^7');
  same ('X1 X2 = S3/S1 + S1^2', ename (bitxor (mul16 (s3, inv16 (s1)), mul16 (s1, s1)), L), 'a^13');
  k = bitxor (1, mul16 (s3, inv16 (pow16 (s1, 3))));
  same ('k = 1 + S3/S1^3 and Tr(k)', sprintf ('%s %s %d', dec2bin (k, 4), ename (k, L), trace2 (k, 19)), '0011 a^4 0');
  y = solve_quadratic16 (k);
  same ('y, y + 1', enames ([y, bitxor(y, 1)], L), 'a^6 a^13');
  same ('X = S1 y', enames ([mul16(s1, y), mul16(s1, bitxor (y, 1))], L), 'a^3 a^10');
  ok = true;
  for w = 1:2
    E = nchoosek (0:14, w);
    for j = 1:rows (E)
      [verdict, found] = bch_decode (E(j, :));
      ok = ok && strcmp (verdict, 'fix') && isequal (found, sort (E(j, :)));
    end
  end
  require ('every single and double error is located', ok);
  BCH_G = 465;
  cw = clmul (0:127, BCH_G);
  E = nchoosek (0:14, 3);
  zero_s1 = 0;
  trace1 = 0;
  wrong = 0;
  other = 0;
  for j = 1:rows (E)
    e = E(j, :);
    [s1, ~] = syndromes (e);
    [verdict, found] = bch_decode (e);
    if (strcmp (verdict, 'flag'))
      if (s1 == 0)
        zero_s1 = zero_s1 + 1;
      else
        trace1 = trace1 + 1;
      end
    else
      word = bitxor (sum (2 .^ e), sum (2 .^ found));
      if (word ~= 0 && any (cw == word))
        wrong = wrong + 1;
      else
        other = other + 1;
      end
    end
  end
  same ('three errors: patterns, S1 = 0, Tr(k) = 1, miscorrected', jn ([rows(E), zero_s1, trace1, wrong]), ...
        '455 35 240 180');
  require ('every three-error pattern is flagged or lands on another codeword', other == 0);
  wt = sum (dec2bin (cw, 15) == '1', 2);
  same ('weight-5 codewords, times C(5, 3)', sprintf ('%d %d', sum (wt == 5), sum (wt == 5) * nchoosek (5, 3)), '18 180');
  sn ('triples a, b, a + b of nonzero elements', 15 * 14 / 6, 35);
end

function check_cubic ()
  [~, L] = gf16 ();
  section ('Worked example: a cubic solved by a linearized polynomial');
  c = root_product ([a16(3), a16(7), a16(12)]);
  same ('coefficients of x^0 to x^3', strjoin (arrayfun (@(v) ename (v, L), c, 'UniformOutput', false), ' '), ...
        'a^7 a^8 a^6 a^0');
  a = c(3);
  b = c(2);
  cc = c(1);
  [AA, BB, C0, Y] = ndgrid (0:15, 0:15, 0:15, 0:15);
  YA = bitxor (Y, AA);
  lhs = bitxor (bitxor (bitxor (pow16 (YA, 3), mul16 (AA, mul16 (YA, YA))), mul16 (BB, YA)), C0);
  rhs = bitxor (bitxor (bitxor (pow16 (Y, 3), mul16 (bitxor (mul16 (AA, AA), BB), Y)), mul16 (AA, BB)), C0);
  require ('(y+a)^3 + a(y+a)^2 + b(y+a) + c = y^3 + (a^2+b)y + (ab+c), all of GF(16)', isequal (lhs, rhs));
  s = bitxor (mul16 (a, a), b);
  t = bitxor (mul16 (a, b), cc);
  same ('s = a^2 + b, t = ab + c', sprintf ('%s %s', ename (s, L), ename (t, L)), 'a^9 a^1');
  Lf = @(y) bitxor (bitxor (pow16 (y, 4), mul16 (s, mul16 (y, y))), mul16 (t, y));
  same ('L(1), L(a), L(a^2), L(a^3)', words (Lf ([1, 2, 4, 8]), 4), '1001 1001 0000 1101');
  same ('as powers', strjoin (arrayfun (@(v) ename (v, L), Lf ([1, 2, 4, 8]), 'UniformOutput', false), ' '), ...
        'a^14 a^14 0 a^13');
  K = 0:15;
  ker = K(Lf (K) == 0);
  same ('kernel of y^4 + a^9 y^2 + a y', enames (ker, L), '0 a^2 a^4 a^10');
  same ('x = y + a^6 for the nonzero y', enames (bitxor (ker(ker > 0), a), L), 'a^3 a^7 a^12');
end

function check_worked ()
  [~, L] = gf16 ();
  section ('Worked example: irreducible polynomials over GF(3)');
  p = 3;
  d4 = divisors (4);
  same ('N_3(4) terms, d = 1 2 4', jn (arrayfun (@mobius, d4) .* 3 .^ (4 ./ d4)), '81 -9 0');
  sn ('N_3(4)', count_irr (3, 4), 18);
  sn ('degree sum 1*3 + 2*3 + 4*18', sum (d4 .* arrayfun (@(d) count_irr (3, d), d4)), 81);
  ok = true;
  for n = 1:4
    M = pp_all_monic (3, n);
    c = 0;
    for j = 1:rows (M)
      c = c + pp_irreducible (M(j, :), 3);
    end
    ok = ok && c == count_irr (3, n);
  end
  require ('N_3(n) by trial division agrees for n = 1 to 4', ok);
  f = [1, 2, 0, 1];
  same ('x^3 + 2x + 1 at 0, 1, 2', jn (arrayfun (@(x) pp_eval (f, x, p), 0:2)), '1 1 1');
  same ('x^2 and x^13 mod f', sprintf ('%s | %s', pp_str (pp_powmod ([0, 1], 2, f, p)), ...
        pp_str (pp_powmod ([0, 1], 13, f, p))), 'x^2 | 2');
  sn ('order of x', pp_x_order (f, p), 26);
  M = pp_all_monic (3, 3);
  nirr = 0;
  nprim = 0;
  for j = 1:rows (M)
    g = M(j, :);
    if (pp_irreducible (g, 3))
      nirr = nirr + 1;
      nprim = nprim + (g(1) ~= 0 && pp_x_order (g, 3) == 26);
    end
  end
  same ('irreducible and primitive cubics over GF(3)', sprintf ('%d %d', nirr, nprim), '8 4');
  sn ('phi(26)/3', phi (26) / 3, 4);

  section ('Worked example: a degree-16 primitive polynomial');
  F16 = 69643;
  same ('prime factors of 65535', jn (pfac (65535)), '3 5 17 257');
  exps = 65535 ./ pfac (65535);
  same ('test exponents', jn (exps), '21845 13107 3855 255');
  same ('x^256 mod f in hexadecimal', dec2hex (frob_x (F16, 8)), 'B2F');
  sn ('gcd(f, x^256 - x)', gcd2 (F16, bitxor (frob_x (F16, 8), 2)), 1);
  same ('x^65536 mod f', pbits (frob_x (F16, 16)), '10');
  vals = arrayfun (@(e) powmod (2, e, F16), exps);
  same ('x^e mod f, decimal', jn (vals), '350 7400 19832 36242');
  same ('x^e mod f, hexadecimal', strjoin (arrayfun (@(v) dec2hex (v, 4), vals, 'UniformOutput', false), ' '), ...
        '015E 1CE8 4D78 8D92');
  same ('phi(65535), and phi(65535)/16', sprintf ('%d %d', phi (65535), phi (65535) / 16), '32768 2048');
  require ('x^16 + x^5 + x^3 + x^2 + 1 is primitive too', rabin2 (65581) && primitive_test2 (65581));

  section ('Worked example: two errors at positions 5 and 11');
  [s1, s3] = syndromes ([5, 11]);
  same ('S1, S3', sprintf ('%s %s %s %s', dec2bin (s1, 4), ename (s1, L), dec2bin (s3, 4), ename (s3, L)), ...
        '1000 a^3 1001 a^14');
  same ('S3/S1^3', ename (mul16 (s3, inv16 (pow16 (s1, 3))), L), 'a^5');
  k = bitxor (1, mul16 (s3, inv16 (pow16 (s1, 3))));
  same ('k and Tr(k)', sprintf ('%s %s %d', dec2bin (k, 4), ename (k, L), trace2 (k, 19)), '0111 a^10 0');
  y = solve_quadratic16 (k);
  same ('y from the network, and y + 1', sprintf ('%s %s %s', dec2bin (y, 4), ename (y, L), ...
        ename (bitxor (y, 1), L)), '0100 a^2 a^8');
  same ('X = S1 y', enames ([mul16(s1, y), mul16(s1, bitxor (y, 1))], L), 'a^5 a^11');

  section ('Worked example: the half-trace in GF(32)');
  L32 = log_table (37);
  same ('H of 1, a, a^2, a^3, a^4', words (half_trace ([1, 2, 4, 8, 16], 37), 5), '00001 01001 01011 10101 01111');
  same ('Tr of 1, a, a^2, a^3, a^4', jn (trace2 ([1, 2, 4, 8, 16], 37)), '1 0 0 1 0');
  want = {'01001 a^29', '00100 a^2', '00010 a^1'};
  E = [1, 7, 19];
  for j = 1:3
    e = E(j);
    kk = powmod (2, e, 37);
    h = half_trace (kk, 37);
    require (sprintf ('Tr(a^%d) = 0 and H^2 + H = a^%d', e, e), ...
             trace2 (kk, 37) == 0 && bitxor (mulmod (h, h, 37), h) == kk);
    same (sprintf ('H(a^%d)', e), sprintf ('%s %s', dec2bin (h, 5), ename (h, L32)), want{j});
  end
end

function check_exercises ()
  [~, L] = gf16 ();
  section ('Exercises');
  same ('ex: N_2(9), 511 = 7 * 73, phi(511), primitive', ...
        sprintf ('%d %s %d %d', count_irr (2, 9), jn (pfac (511)), phi (511), phi (511) / 9), '56 7 73 432 48');
  sn ('ex: degree-9 irreducibles whose x has order 73', sum (x_orders (irreducibles (9)) == 73), 8);
  M = pp_all_monic (3, 2);
  quads = {};
  ords = [];
  for j = 1:rows (M)
    if (pp_irreducible (M(j, :), 3))
      quads{end + 1} = pp_str (M(j, :));
      ords(end + 1) = pp_x_order (M(j, :), 3);
    end
  end
  same ('ex: monic irreducible quadratics over GF(3)', strjoin (quads, ' , '), 'x^2 + 1 , x^2 + x + 2 , x^2 + 2x + 2');
  same ('ex: orders of x for them', jn (ords), '4 8 8');
  f = 127;
  same ('ex: sextic, r = 2 and r = 3 gcds', sprintf ('%s %s', pbits (gcd2 (f, bitxor (frob_x (f, 3), 2))), ...
        pbits (gcd2 (f, bitxor (frob_x (f, 2), 2)))), '1111111 1');
  f = 31;
  same ('ex: all-ones quartic, gcd with x^4 - x, x^16 mod f, order', ...
        sprintf ('%d %s %d', gcd2 (f, bitxor (frob_x (f, 2), 2)), pbits (frob_x (f, 4)), x_orders (f)), '1 10 5');
  sn ('ex: phi(5)/4', phi (5) / 4, 1);
  sn ('ex: Tr(a^3) in GF(16)', trace2 (a16 (3), 19), 1);
  same ('ex: a^5 + a^10', dec2bin (bitxor (a16 (5), a16 (10)), 4), '0001');
  sn ('ex: Chien for the length-15 code, t = 2', 15 * 2, 30);
  same ('ex: x^4 + 1 = (x + 1)^4', pbits (powmod (3, 4, 2 ^ 20)), '10001');
  same ('ex: gcd(x^4 + 1, its derivative)', pbits (gcd2 (17, derivative2 (17))), '10001');
end


printf ('Chapter 38: Irreducible Polynomials and Root Finding\n');
check_opening ();
check_counting ();
check_irreducibility ();
check_primitivity ();
check_linearized ();
check_roots ();
check_berlekamp ();
check_cz ();
check_quadratics ();
check_coding ();
check_cubic ();
check_worked ();
check_exercises ();
printf ('\nAll chapter 38 numbers reproduced.\n');
