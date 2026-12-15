% Reproduce every number in chapter 35 of Error Correction Coding,
% "Constructing Galois Fields", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch35_constructing_galois_fields.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch35_constructing_galois_fields.py
% and prints the same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. All the arithmetic is on whole numbers small enough for a double
% to hold exactly, so every comparison is exact. An element of GF(2^m) is a
% whole number below 2^m whose bit i is the coefficient of x^i, so addition is
% bitxor and multiplication is the carry-less product followed by reduction
% modulo the field's polynomial. An element c0 + c1*beta of GF(9) is the number
% c0 + 3*c1, written as the two digits c1 c0. A table indexed by a field
% element or an exponent is stored one place to the right, because Octave
% counts from 1.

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


% Polynomials over GF(2) as whole numbers --------------------------------------

function d = deg2 (a)
  if (a == 0)
    d = -1;
  else
    d = numel (dec2bin (a)) - 1;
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

function s = bits (a, width)
  s = dec2bin (a, width);
end

function s = words (v, width)
  s = strjoin (arrayfun (@(x) dec2bin (x, width), v(:)', 'UniformOutput', false), ' ');
end

function a = times_alpha (a, p)
  % Multiply by x and reduce: one shift, then the modulus XORed in if the top bit fell out.
  a = a * 2;
  if (bitand (floor (a / 2 ^ deg2 (p)), 1))
    a = bitxor (a, p);
  end
end

function out = power_list (a, p)
  % a^0, a^1, ... up to the power just before 1 comes back.
  out = 1;
  v = a;
  while (v ~= 1)
    out(end + 1) = v;
    v = mulmod (v, a, p);
    if (numel (out) > 2 ^ deg2 (p))
      error ('the powers never return to 1');
    end
  end
end

function k = order2 (a, p)
  k = numel (power_list (a, p));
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

function ok = is_primitive2 (p)
  ok = is_irreducible2 (p) && order2 (2, p) == 2 ^ deg2 (p) - 1;
end

function lg = log_table (p)
  % lg(w + 1) is the exponent k with alpha^k = w.
  pw = power_list (2, p);
  lg = -ones (1, 2 ^ deg2 (p));
  for k = 0:numel (pw) - 1
    lg(pw(k + 1) + 1) = k;
  end
end

function z = zech2 (p)
  % z(n) = Z(n) for n = 1, ..., q - 2, where alpha^Z(n) = 1 + alpha^n.
  pw = power_list (2, p);
  lg = log_table (p);
  z = zeros (1, numel (pw) - 1);
  for n = 1:numel (pw) - 1
    z(n) = lg(bitxor (pw(n + 1), 1) + 1);
  end
end

function c = xor_count (p)
  % XOR gates in the multiply-by-alpha circuit: one for each middle term of p.
  c = sum (dec2bin (p) == '1') - 2;
end


% GF(9) as GF(3)[x]/(x^2 + b x + c) --------------------------------------------

function r = mul9 (u, v, b, c)
  u0 = mod (u, 3); u1 = floor (u / 3);
  v0 = mod (v, 3); v1 = floor (v / 3);
  k0 = u0 * v0;
  k1 = u0 * v1 + u1 * v0;
  k2 = u1 * v1;
  % x^2 = -b x - c
  r0 = mod (k0 - c * k2, 3);
  r1 = mod (k1 - b * k2, 3);
  r = r0 + 3 * r1;
end

function r = add9 (u, v)
  r = mod (mod (u, 3) + mod (v, 3), 3) + 3 * mod (floor (u / 3) + floor (v / 3), 3);
end

function s = word9 (u)
  s = sprintf ('%d%d', floor (u / 3), mod (u, 3));
end

function s = words9 (v)
  s = strjoin (arrayfun (@(x) word9 (x), v(:)', 'UniformOutput', false), ' ');
end

function out = power_list9 (a, b, c)
  out = 1;
  v = a;
  while (v ~= 1)
    out(end + 1) = v;
    v = mul9 (v, a, b, c);
    if (numel (out) > 9)
      error ('the powers never return to 1');
    end
  end
end

function k = order9 (a, b, c)
  k = numel (power_list9 (a, b, c));
end

function ok = irreducible_quadratic3 (b, c)
  r = 0:2;
  ok = all (mod (r .* r + b * r + c, 3) ~= 0);
end

function z = zech9 (b, c)
  % z{n + 1} is Z(n) for n = 0, ..., 7 as a string, with -inf where 1 + beta^n is 0.
  pw = power_list9 (3, b, c);
  lg = -ones (1, 9);
  for k = 0:7
    lg(pw(k + 1) + 1) = k;
  end
  z = cell (1, 8);
  for n = 0:7
    s = add9 (1, pw(n + 1));
    if (s == 0)
      z{n + 1} = '-inf';
    else
      z{n + 1} = sprintf ('%d', lg(s + 1));
    end
  end
end

function s = pairs3 (list)
  % (b, c) pairs, one per row, written as (b,c) joined by spaces.
  parts = cell (1, rows (list));
  for i = 1:rows (list)
    parts{i} = sprintf ('(%d,%d)', list(i, 1), list(i, 2));
  end
  s = strjoin (parts, ' ');
end


% The checks -------------------------------------------------------------------

function check_opening ()
  GF8 = 11;
  section ('The opening example: the powers of alpha in GF(2)[x]/(x^3 + x + 1)');
  pw = power_list (2, GF8);
  same ('alpha^0 to alpha^6', words (pw, 3), '001 010 100 011 110 111 101');
  same ('alpha^7', bits (mulmod (pw(7), 2, GF8), 3), '001');
  require ('the seven powers are the seven nonzero words', isequal (sort (pw), 1:7));
  lg = log_table (GF8);
  same ('exponents of 110 and 111', jn ([lg(7), lg(8)]), '4 5');
  sn ('4 + 5 reduced mod 7', mod (4 + 5, 7), 2);
  same ('110 times 111 through the exponents', bits (pw(mod (lg(7) + lg(8), 7) + 1), 3), '100');
  same ('(x^2 + x)(x^2 + x + 1) before reduction', bits (clmul (6, 7), 5), '10010');
  same ('110 times 111 by long multiplication', bits (mulmod (6, 7, GF8), 3), '100');
  inverses = arrayfun (@(w) pw(mod (7 - lg(w + 1), 7) + 1), 1:7);
  same ('inverses of 001 to 111 through the exponents', words (inverses, 3), '001 101 110 111 010 011 100');
end

function check_powers ()
  GF4 = 7; GF8 = 11; GF16 = 19;
  section ('Powers of a single element');
  names = {'GF(4)', 'GF(8)', 'GF(16)'};
  polys = [GF4, GF8, GF16];
  for i = 1:3
    p = polys(i);
    q1 = 2 ^ deg2 (p) - 1;
    ok = true;
    for a = 1:q1
      ok = ok && order2 (a, p) <= q1;
    end
    require (sprintf ('in %s every nonzero element''s powers return to 1', names{i}), ok);
  end
  ok = true;
  for a = 1:8
    ok = ok && order9 (a, 1, 2) <= 8;
  end
  require ('in GF(9) every nonzero element''s powers return to 1', ok);
  same ('orders of 001 to 111 in GF(8)', jn (arrayfun (@(a) order2 (a, GF8), 1:7)), '1 7 7 7 7 7 7');
  pw = power_list (2, GF8);
  ok = true;
  for a = 0:20
    for b = 0:20
      ok = ok && ((pw(mod (a, 7) + 1) == pw(mod (b, 7) + 1)) == (mod (a - b, 7) == 0));
    end
  end
  require ('alpha^a = alpha^b exactly when a = b mod 7, a, b in 0..20', ok);
  ok = true;
  for a = 0:6
    for b = 0:6
      ok = ok && mulmod (pw(a + 1), pw(b + 1), GF8) == pw(mod (a + b, 7) + 1);
    end
  end
  require ('alpha^a alpha^b = alpha^((a + b) mod 7) for all a, b', ok);
end

function check_gf4 ()
  GF4 = 7;
  section ('The field with four elements');
  irr = [];
  for p = 4:7
    if (is_irreducible2 (p))
      irr(end + 1) = p;
    end
  end
  same ('irreducible polynomials of degree 2 over GF(2)', words (irr, 3), '111');
  same ('alpha^0, alpha^1, alpha^2 modulo x^2 + x + 1', words (power_list (2, GF4), 2), '01 10 11');
  same ('alpha^3', bits (mulmod (3, 2, GF4), 2), '01');
  same ('addition table, row 11', words (bitxor (3, 0:3), 2), '11 10 01 00');
  same ('multiplication table, row 10', words (arrayfun (@(b) mulmod (2, b, GF4), 0:3), 2), '00 10 11 01');
  same ('multiplication table, row 11', words (arrayfun (@(b) mulmod (3, b, GF4), 0:3), 2), '00 11 01 10');
  same ('orders of 01, 10, 11', jn (arrayfun (@(a) order2 (a, GF4), 1:3)), '1 3 3');
  same ('11 times 11', bits (mulmod (3, 3, GF4), 2), '10');
  same ('10 times 11', bits (mulmod (2, 3, GF4), 2), '01');
end

function check_gf8 ()
  GF8 = 11; GF8_OTHER = 13;
  section ('Three representations of GF(8)');
  lg = log_table (GF8);
  same ('exponent of each word 001 to 111', jn (lg(2:8)), '0 1 3 2 6 4 5');
  irr = [];
  for p = 8:15
    if (is_irreducible2 (p))
      irr(end + 1) = p;
    end
  end
  same ('irreducible cubics over GF(2)', words (irr, 4), '1011 1101');
  sn ('how many of them are primitive', sum (arrayfun (@(p) is_primitive2 (p), irr)), 2);
  same ('powers of alpha modulo x^3 + x^2 + 1', words (power_list (2, GF8_OTHER), 3), '001 010 100 101 111 011 110');
  pw = power_list (2, GF8);
  same ('101 times 011 (exercise)', bits (mulmod (5, 3, GF8), 3), '100');
  same ('101 divided by 011 (exercise)', bits (pw(mod (lg(6) - lg(4), 7) + 1), 3), '011');
  require ('011 times 011 equals 101 (the division check)', mulmod (3, 3, GF8) == 5);
  roots = [];
  for k = 0:6
    if (bitxor (bitxor (pw(mod (3 * k, 7) + 1), pw(k + 1)), 1) == 0)
      roots(end + 1) = k;
    end
  end
  same ('exponents k with alpha^k a root of x^3 + x + 1', jn (roots), '1 2 4');
  same ('alpha^6 + alpha^2 + 1', bits (bitxor (bitxor (pw(7), pw(3)), 1), 3), '000');
  same ('alpha^12 = alpha^5, plus alpha^4 plus 1', bits (bitxor (bitxor (pw(mod (12, 7) + 1), pw(5)), 1), 3), '000');
end

function check_gf16 ()
  GF16 = 19; GF16_FLAT = 31; GF16_MIRROR = 25;
  section ('Primitive polynomials and GF(16)');
  pw = power_list (2, GF16);
  same ('alpha^0 to alpha^7 modulo x^4 + x + 1', words (pw(1:8), 4), '0001 0010 0100 1000 0011 0110 1100 1011');
  same ('alpha^8 to alpha^14', words (pw(9:end), 4), '0101 1010 0111 1110 1111 1101 1001');
  same ('alpha^15', bits (mulmod (pw(15), 2, GF16), 4), '0001');
  sn ('order of alpha modulo x^4 + x + 1', order2 (2, GF16), 15);
  roots16 = [];
  for k = 0:14
    if (bitxor (bitxor (pw(mod (4 * k, 15) + 1), pw(k + 1)), 1) == 0)
      roots16(end + 1) = k;
    end
  end
  same ('exponents k with alpha^k a root of x^4 + x + 1', jn (roots16), '1 2 4 8');
  same ('(x + 1)(x^4 + x^3 + x^2 + x + 1)', bits (clmul (3, GF16_FLAT), 6), '100001');
  flat = power_list (2, GF16_FLAT);
  same ('powers of alpha modulo x^4 + x^3 + x^2 + x + 1', words (flat, 4), '0001 0010 0100 1000 1111');
  sn ('order of alpha modulo x^4 + x^3 + x^2 + x + 1', order2 (2, GF16_FLAT), 5);
  require ('x^4 + x^3 + x^2 + x + 1 is irreducible', is_irreducible2 (GF16_FLAT));
  sn ('order of alpha + 1 in that field', order2 (3, GF16_FLAT), 15);
  b = 3;
  b2 = mulmod (b, b, GF16_FLAT);
  b3 = mulmod (b2, b, GF16_FLAT);
  b4 = mulmod (b2, b2, GF16_FLAT);
  b5 = mulmod (b4, b, GF16_FLAT);
  same ('(alpha + 1)^3 there', bits (b3, 4), '1111');
  same ('(alpha + 1)^4 = alpha^4 + 1 there', bits (b4, 4), '1110');
  same ('(alpha + 1)^5 there', bits (b5, 4), '1101');
  cyc = [];
  back = true;
  for start = [3 5]
    v = start;
    for k = 1:5
      cyc(end + 1) = v;
      v = times_alpha (v, GF16_FLAT);
    end
    back = back && v == start;
  end
  same ('times alpha from 0011 and from 0101 there', words (cyc, 4), '0011 0110 1100 0111 1110 0101 1010 1011 1001 1101');
  require ('both return to their start after five steps', back);
  irr = [];
  for p = 16:31
    if (is_irreducible2 (p))
      irr(end + 1) = p;
    end
  end
  same ('irreducible quartics over GF(2)', words (irr, 5), '10011 11001 11111');
  prim = irr(arrayfun (@(p) is_primitive2 (p), irr));
  same ('the primitive ones', words (prim, 5), '10011 11001');
  mirror = power_list (2, GF16_MIRROR);
  same ('powers of alpha modulo x^4 + x^3 + 1, first eight', words (mirror(1:8), 4), ...
        '0001 0010 0100 1000 1001 1011 1111 0111');
  same ('the last seven', words (mirror(9:end), 4), '1110 0101 1010 1101 0011 0110 1100');
  orders = arrayfun (@(a) order2 (a, GF16), 1:15);
  same ('orders 1, 3, 5, 15: how many elements of each', ...
        jn (arrayfun (@(k) sum (orders == k), [1 3 5 15])), '1 2 4 8');
  ok = true;
  for k = 0:14
    ok = ok && order2 (pw(k + 1), GF16) == 15 / gcd (k, 15);
  end
  require ('alpha^k has order 15 / gcd(k, 15) for k = 0 to 14', ok);
  k = 0:14;
  same ('exponents k of the primitive elements', jn (k(gcd (k, 15) == 1)), '1 2 4 7 8 11 13 14');
  chains = [mod(1 * 2 .^ (0:3), 15), mod(7 * 2 .^ (0:3), 15)];
  same ('doubling chains of those exponents mod 15, from 1 and from 7', jn (chains), '1 2 4 8 7 14 13 11');
  same ('orders of alpha^3, alpha^5, alpha^6', jn (arrayfun (@(k) order2 (pw(k + 1), GF16), [3 5 6])), '5 3 5');
  cases = [31 30; 63 36; 255 128; 8 4; 15 8];
  for i = 1:rows (cases)
    q = cases(i, 1);
    k = 0:q - 1;
    sn (sprintf ('primitive elements of a field with %d elements', q + 1), sum (gcd (k, q) == 1), cases(i, 2));
  end
  irr_counts = zeros (1, 7);
  prim_counts = zeros (1, 7);
  for m = 2:8
    for p = 2 ^ m:2 ^ (m + 1) - 1
      if (is_irreducible2 (p))
        irr_counts(m - 1) = irr_counts(m - 1) + 1;
        prim_counts(m - 1) = prim_counts(m - 1) + is_primitive2 (p);
      end
    end
  end
  same ('irreducible polynomials of degree 2 to 8', jn (irr_counts), '1 2 3 6 9 18 30');
  same ('primitive polynomials of degree 2 to 8', jn (prim_counts), '1 2 2 6 6 18 16');
  same ('nonzero elements of GF(2^m), m = 2 to 8', jn (2 .^ (2:8) - 1), '3 7 15 31 63 127 255');
  prod_m = prim_counts .* (2:8);
  same ('primitive polynomials times their degree, m = 2 to 8', jn (prod_m), '2 6 8 30 36 126 128');
  ok = true;
  for m = 2:8
    n = 2 ^ m - 1;
    ok = ok && (prod_m(m - 1) == sum (gcd (0:n - 1, n) == 1));
  end
  require ('that product is the number of primitive elements of GF(2^m)', ok);
  require ('x^8 + x^4 + x^3 + x^2 + 1 is primitive', is_primitive2 (285));
  tri = 0;
  for k = 1:7
    tri = tri + is_irreducible2 (256 + 2 ^ k + 1);
  end
  sn ('irreducible trinomials x^8 + x^k + 1, k = 1 to 7', tri, 0);
end

function check_gf9 ()
  section ('GF(9), a field of characteristic three');
  irr = zeros (0, 2);
  for b = 0:2
    for c = 0:2
      if (irreducible_quadratic3 (b, c))
        irr(end + 1, :) = [b c];
      end
    end
  end
  same ('irreducible monic quadratics x^2 + bx + c, as (b, c)', pairs3 (irr), '(0,1) (1,2) (2,2)');
  same ('powers of alpha modulo x^2 + 1', words9 (power_list9 (3, 0, 1)), '01 10 02 20');
  sn ('order of alpha modulo x^2 + 1', order9 (3, 0, 1), 4);
  sn ('order of 1 + alpha modulo x^2 + 1', order9 (4, 0, 1), 8);
  same ('(1 + alpha)^2 modulo x^2 + 1', word9 (mul9 (4, 4, 0, 1)), '20');
  u = 1:8;
  eight = u(arrayfun (@(x) order9 (x, 0, 1), u) == 8);
  same ('elements of order 8 modulo x^2 + 1', words9 (eight), '11 12 21 22');
  sq = mul9 (4, 4, 0, 1);
  value = add9 (add9 (sq, 4), 2);
  same ('(1 + alpha)^2 + (1 + alpha) + 2 modulo x^2 + 1', word9 (value), '00');
  pw = power_list9 (3, 1, 2);
  same ('powers of beta modulo x^2 + x + 2', words9 (pw), '01 10 21 22 02 20 12 11');
  same ('beta^4', word9 (pw(5)), '02');
  keep = arrayfun (@(i) order9 (3, irr(i, 1), irr(i, 2)) == 8, 1:rows (irr));
  same ('primitive monic quadratics, as (b, c)', pairs3 (irr(keep, :)), '(1,2) (2,2)');
  orders = arrayfun (@(x) order9 (x, 1, 2), 1:8);
  same ('orders 1, 2, 4, 8: how many elements of each', ...
        jn (arrayfun (@(k) sum (orders == k), [1 2 4 8])), '1 1 2 4');
  same ('1 + 1 + 1 in GF(9)', word9 (add9 (add9 (1, 1), 1)), '00');
  ok = true;
  for k = 0:7
    ok = ok && add9 (pw(mod (k + 4, 8) + 1), pw(k + 1)) == 0;
  end
  require ('beta^(k + 4) = -beta^k for k = 0 to 7', ok);
  same ('21 times 12', word9 (mul9 (7, 5, 1, 2)), '01');
  same ('21 plus 12', word9 (add9 (7, 5)), '00');
  roots = [];
  for k = 0:7
    if (add9 (mul9 (pw(k + 1), pw(k + 1), 1, 2), 1) == 0)
      roots(end + 1) = k;
    end
  end
  same ('exponents k with beta^k a root of x^2 + 1', jn (roots), '2 6');
  same ('those roots as words', words9 (pw(roots + 1)), '21 12');
end

function check_logs ()
  GF8 = 11; GF16 = 19;
  section ('Log and antilog tables');
  pw = power_list (2, GF16);
  lg = log_table (GF16);
  same ('antilog table of GF(16) as numbers, k = 0 to 14', jn (pw), '1 2 4 8 3 6 12 11 5 10 7 14 15 13 9');
  same ('log table, words 1 to 15', jn (lg(2:16)), '0 1 4 2 8 5 10 3 14 9 7 6 13 11 12');
  same ('logs of 1011 and 0111', jn ([lg(12), lg(8)]), '7 10');
  same ('1011 times 0111 through the tables', bits (pw(mod (lg(12) + lg(8), 15) + 1), 4), '0100');
  same ('1011 times 0111 by long multiplication', bits (mulmod (11, 7, GF16), 4), '0100');
  sn ('5 - 13 reduced mod 15', mod (5 - 13, 15), 7);
  same ('0110 divided by 1101', bits (pw(mod (lg(7) - lg(14), 15) + 1), 4), '1011');
  same ('1011 times 1101, the check', bits (mulmod (11, 13, GF16), 4), '0110');
  same ('inverse of 1001', bits (pw(mod (15 - lg(10), 15) + 1), 4), '0010');
  same ('1001 times 0010, the check', bits (mulmod (9, 2, GF16), 4), '0001');
  sn ('7 times the log of 1100, mod 15', mod (7 * lg(13), 15), 12);
  same ('1100 to the seventh', bits (pw(mod (7 * lg(13), 15) + 1), 4), '1111');
  ok = true;
  for a = 1:15
    for b = 1:15
      ok = ok && pw(mod (lg(a + 1) + lg(b + 1), 15) + 1) == mulmod (a, b, GF16);
    end
  end
  require ('table products equal direct products in GF(16), all 225 pairs', ok);
  lg8 = log_table (GF8);
  pw8 = power_list (2, GF8);
  ok = true;
  for a = 1:7
    for b = 1:7
      ok = ok && pw8(mod (lg8(a + 1) + lg8(b + 1), 7) + 1) == mulmod (a, b, GF8);
    end
  end
  require ('table products equal direct products in GF(8), all 49 pairs', ok);
  pw9 = power_list9 (3, 1, 2);
  lg9 = -ones (1, 9);
  for k = 0:7
    lg9(pw9(k + 1) + 1) = k;
  end
  ok = true;
  for a = 1:8
    for b = 1:8
      ok = ok && pw9(mod (lg9(a + 1) + lg9(b + 1), 8) + 1) == mul9 (a, b, 1, 2);
    end
  end
  require ('table products equal direct products in GF(9), all 64 pairs', ok);
  sn ('bits in a full GF(16) product table', 16 * 16 * 4, 1024);
  sn ('bits in a log table and an antilog table of GF(16)', 2 * 16 * 4, 128);
  sn ('bytes in a full GF(256) product table', 256 * 256, 65536);
  sn ('bytes in its log and antilog tables', 2 * 256, 512);
  same ('1101 times 1110 (worked example)', bits (pw(mod (lg(14) + lg(15), 15) + 1), 4), '1010');
  sn ('13 + 11 reduced mod 15', mod (13 + 11, 15), 9);
  require ('1101 times 1110 by long multiplication agrees', mulmod (13, 14, GF16) == 10);
  same ('0011 divided by 1011 (worked example)', bits (pw(mod (lg(4) - lg(12), 15) + 1), 4), '1111');
  sn ('4 - 7 reduced mod 15', mod (4 - 7, 15), 12);
  require ('1111 times 1011 is 0011', mulmod (15, 11, GF16) == 3);
end

function r = zech_add (m, n, pw, z16)
  if (m == n)
    r = 0;
  else
    r = pw(mod (m + z16(mod (n - m, 15)), 15) + 1);
  end
end

function check_zech ()
  GF8 = 11; GF16 = 19;
  section ('Zech logarithms');
  z16 = zech2 (GF16);
  same ('Z(1) to Z(14) in GF(16)', jn (z16), '4 8 14 1 10 13 9 2 7 5 12 11 6 3');
  pairs = unique ([min(1:14, z16); max(1:14, z16)]', 'rows');
  parts = arrayfun (@(i) sprintf ('%d-%d', pairs(i, 1), pairs(i, 2)), 1:rows (pairs), 'UniformOutput', false);
  same ('the pairs n, Z(n)', strjoin (parts, ' '), '1-4 2-8 3-14 5-10 6-13 7-9 11-12');
  z8 = zech2 (GF8);
  same ('Z(1) to Z(6) in GF(8)', jn (z8), '3 6 1 5 4 2');
  require ('Z(Z(n)) = n in GF(8) and GF(16)', isequal (z8(z8), 1:6) && isequal (z16(z16), 1:14));
  pw = power_list (2, GF16);
  sn ('alpha^3 + alpha^7: exponent 3 + Z(4)', 3 + z16(4), 4);
  same ('alpha^3 + alpha^7 as a word', bits (pw(mod (3 + z16(4), 15) + 1), 4), '0011');
  same ('1000 XOR 1011', bits (bitxor (8, 11), 4), '0011');
  ok = true;
  for m = 0:14
    for n = 0:14
      ok = ok && zech_add (m, n, pw, z16) == bitxor (pw(m + 1), pw(n + 1));
    end
  end
  require ('Zech addition equals XOR in GF(16), all 225 pairs', ok);
  sn ('alpha^6 + alpha^9: exponent 6 + Z(3) mod 15', mod (6 + z16(3), 15), 5);
  sn ('then plus alpha^13: exponent 5 + Z(8)', 5 + z16(8), 7);
  same ('alpha^6 + alpha^9 + alpha^13 as a word', bits (bitxor (bitxor (pw(7), pw(10)), pw(14)), 4), '1011');
  pw8 = power_list (2, GF8);
  same ('alpha^2 + alpha^5 in GF(8) (exercise)', bits (pw8(mod (2 + z8(3), 7) + 1), 3), '011');
  require ('100 XOR 111 is 011', bitxor (4, 7) == 3);
  z9 = zech9 (1, 2);
  same ('Z(0) to Z(7) in GF(9)', strjoin (z9, ' '), '4 7 3 5 -inf 2 1 6');
  ok = true;
  for n = 0:7
    if (~strcmp (z9{n + 1}, '-inf'))
      ok = ok && strcmp (z9{mod (-n, 8) + 1}, sprintf ('%d', mod (str2double (z9{n + 1}) - n, 8)));
    end
  end
  require ('Z(-n) = Z(n) - n in GF(9) where both are finite', ok);
  ok = true;
  for n = 1:14
    ok = ok && z16(mod (-n, 15)) == mod (z16(n) - n, 15);
  end
  require ('Z(-n) = Z(n) - n in GF(16)', ok);
  pw9 = power_list9 (3, 1, 2);
  sn ('beta^6 - beta: exponent 6 + Z(5 - 6)', mod (6 + str2double (z9{mod (5 - 6, 8) + 1}), 8), 4);
  same ('beta^6 - beta as a word', word9 (add9 (pw9(7), pw9(6))), '02');
  same ('12 minus 10, digit by digit', word9 (add9 (5, mul9 (3, 2, 1, 2))), '02');
end

function t = end_around (a, b)
  t = a + b;
  t = bitand (t, 15) + floor (t / 16);
end

function check_hardware ()
  GF8 = 11; GF16 = 19; GF16_FLAT = 31;
  section ('Multiplying by alpha in hardware');
  seq = zeros (1, 15);
  s = 1;
  for i = 1:15
    seq(i) = s;
    s = times_alpha (s, GF16);
  end
  same ('register after 15 clocks, from 0001', bits (s, 4), '0001');
  require ('the 15 states are the antilog table', isequal (seq, power_list (2, GF16)));
  same ('states after clocks 3, 4, 5', words (seq(4:6), 4), '1000 0011 0110');
  ok = true;
  for w = 0:15
    top = floor (w / 8);
    ok = ok && times_alpha (w, GF16) == bitxor (bitor (bitand (w * 2, 14), top), top * 2);
  end
  require ('next state is b2 b1 (b0 xor b3) b3 for all 16 words', ok);
  s = 1;
  for i = 1:5
    s = times_alpha (s, GF16_FLAT);
  end
  sn ('register with x^4 + x^3 + x^2 + x + 1, period', 5 * (s == 1), 5);
  same ('XOR gates for x^4 + x + 1 and x^3 + x + 1', jn ([xor_count(GF16), xor_count(GF8)]), '1 1');
  sn ('XOR gates for x^4 + x^3 + x^2 + x + 1', xor_count (GF16_FLAT), 3);
  sn ('XOR gates for x^8 + x^4 + x^3 + x^2 + 1', xor_count (285), 3);
  pw = power_list (2, GF16);
  lg = log_table (GF16);
  antilog16 = [pw, 1];
  ok = true;
  for a = 0:14
    for b = 0:14
      t = end_around (a, b);
      ok = ok && t >= 0 && t <= 15;
    end
  end
  require ('end-around-carry sums stay in 0 to 15 for logs 0 to 14', ok);
  ok = true;
  for a = 1:15
    for b = 1:15
      ok = ok && antilog16(end_around (lg(a + 1), lg(b + 1)) + 1) == mulmod (a, b, GF16);
    end
  end
  require ('antilog entry 15 = 0001 makes the end-around adder exact', ok);
  sn ('7 + 10 through the end-around adder', end_around (7, 10), 2);
  sn ('6 + 9 through the end-around adder', end_around (6, 9), 15);
end


printf ('Chapter 35: Constructing Galois Fields\n');
check_opening ();
check_powers ();
check_gf4 ();
check_gf8 ();
check_gf16 ();
check_gf9 ();
check_logs ();
check_zech ();
check_hardware ();
printf ('\nAll chapter 35 numbers reproduced.\n');
