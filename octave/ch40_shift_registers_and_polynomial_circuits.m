% Reproduce every number in chapter 40 of Error Correction Coding,
% "Shift Registers and Polynomial Circuits", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch40_shift_registers_and_polynomial_circuits.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch40_shift_registers_and_polynomial_circuits.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary polynomial is a row of coefficients, and the comment
% beside each one says whether it runs from the constant term up or from the
% top degree down. A register state is printed as a string of bits, in the
% same order the Python route prints it.
%
% The roads differ from the Python route on purpose. A Fibonacci register is
% run as a state vector multiplied by its state-transition matrix modulo 2, and
% a Galois register as a column multiplied by the matrix of "times x modulo
% p". A period is the first time the state comes back. The primitive
% polynomials of degree 1 to 8 are counted by raising each companion matrix to
% 2^m - 1 and to 2^m - 1 over each prime factor, with the factors from
% factor(), and phi is counted with gcd. Products are conv() modulo 2, the
% register states of a divider are the remainders of the prefixes of the
% dividend by long division, and an encoder's states are those of the prefixes
% shifted up by the degree. Autocorrelation is a dot product of plus and minus
% one rows rotated with circshift. GF(16) multiplication goes through log and
% antilog tables, and the descrambler is a convolution. The long O.150
% patterns run on a whole-number state with bitshift and bitxor, and their
% primitivity is the order test on companion matrices.

1;


% Helpers ----------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', v);
end

function s = jn (v)
  if (isempty (v))
    s = '';
  else
    s = strjoin (arrayfun (@(x) sprintf ('%d', x), v(:)', 'UniformOutput', false), ' ');
  end
end

function s = bstr (v)
  s = char (double (v(:)') + '0');
end

function same (label, c, s)
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    printf ('  %-62s %s\n', label, 'holds');
  else
    printf ('  %-62s %s\n', label, 'FAILS');
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

function t = ptext (c)
  % c runs from the constant term up
  c = mod (c, 2);
  d = find (c, 1, 'last') - 1;
  parts = {};
  for k = d:-1:0
    if (c(k + 1))
      if (k == 0)
        parts{end + 1} = '1';
      elseif (k == 1)
        parts{end + 1} = 'x';
      else
        parts{end + 1} = sprintf ('x^%d', k);
      end
    end
  end
  t = strjoin (parts, ' + ');
end

function r = prem (a, g)
  % remainder of a by g, both from the top degree down; r has numel (g) - 1 entries
  a = mod (a(:)', 2);
  g = mod (g(:)', 2);
  m = numel (g) - 1;
  for i = 1:(numel (a) - m)
    if (a(i))
      a(i:i + m) = mod (a(i:i + m) + g, 2);
    end
  end
  if (numel (a) < m)
    a = [zeros(1, m - numel (a)), a];
  end
  r = a(end - m + 1:end);
end

function [q, r] = pdivide (a, g)
  % quotient and remainder, both from the top degree down
  a = mod (a(:)', 2);
  m = numel (g) - 1;
  n = numel (a) - m;
  q = zeros (1, n);
  for i = 1:n
    q(i) = a(i);
    if (a(i))
      a(i:i + m) = mod (a(i:i + m) + g, 2);
    end
  end
  r = a(end - m + 1:end);
end

function A = fib_matrix (taps, m)
  % state (s_t, ..., s_(t+m-1)) goes to (s_(t+1), ..., s_(t+m))
  A = [zeros(m - 1, 1), eye(m - 1); zeros(1, m)];
  for k = taps
    A(m, m - k + 1) = 1;
  end
end

function s = fib_seq (taps, window, len)
  m = numel (window);
  A = fib_matrix (taps, m);
  x = window(:);
  s = zeros (1, len);
  for t = 1:len
    s(t) = x(1);
    x = mod (A * x, 2);
  end
end

function M = galois_matrix (p)
  % p runs from the constant term up; columns are x^0 .. x^(m-1)
  m = numel (p) - 1;
  M = [[zeros(1, m - 1); eye(m - 1)], p(1:m)'];
end

function R = mpow2 (A, e)
  R = eye (rows (A));
  B = A;
  while (e > 0)
    if (mod (e, 2) == 1)
      R = mod (R * B, 2);
    end
    B = mod (B * B, 2);
    e = floor (e / 2);
  end
end

function ok = full_order (p)
  % order test on the companion matrix of p, p from the constant term up
  n = numel (p) - 1;
  M = galois_matrix (p);
  big = 2 ^ n - 1;
  ok = isequal (mpow2 (M, big), eye (n));
  if (big > 1)
    for q = unique (factor (big))
      ok = ok && ~isequal (mpow2 (M, big / q), eye (n));
    end
  end
end

function k = matrix_order (M)
  n = rows (M);
  P = M;
  k = 1;
  while (~isequal (P, eye (n)))
    P = mod (P * M, 2);
    k = k + 1;
  end
end

function v = to_int (bitsrow)
  % bits from the top degree down to a whole number
  v = sum (bitsrow .* 2 .^ (numel (bitsrow) - 1:-1:0));
end

function [nxt] = next_table (p)
  m = numel (p) - 1;
  M = galois_matrix (p);
  states = dec2bin (1:2 ^ m - 1, m) - '0';      % rows, top degree first
  cols = fliplr (states)';                       % columns, constant term first
  moved = mod (M * cols, 2);
  nxt = to_int_rows (fliplr (moved'));
end

function v = to_int_rows (B)
  v = (B * (2 .^ (columns (B) - 1:-1:0))')';
end

function [lens, cyc] = cycles_of (p)
  nxt = next_table (p);
  n = numel (nxt);
  seen = false (1, n);
  lens = [];
  cyc = {};
  for s0 = 1:n
    if (~seen(s0))
      c = [];
      a = s0;
      while (~seen(a))
        seen(a) = true;
        c(end + 1) = a;
        a = nxt(a);
      end
      lens(end + 1) = numel (c);
      cyc{end + 1} = c;
    end
  end
  lens = sort (lens);
end

function [vals, lens] = runs_of (s)
  s = s(:)';
  d = find (s ~= s([end, 1:end - 1]), 1);
  r = s([d:end, 1:d - 1]);
  b = [1, find(diff(r) ~= 0) + 1, numel(r) + 1];
  lens = diff (b);
  vals = r(b(1:end - 1));
end

function [z, o] = run_counts (s, longest)
  [vals, lens] = runs_of (s);
  z = arrayfun (@(k) sum (vals == 0 & lens == k), 1:longest);
  o = arrayfun (@(k) sum (vals == 1 & lens == k), 1:longest);
end

function p = return_time (A, x0)
  x = mod (A * x0, 2);
  p = 1;
  while (~isequal (x, x0))
    x = mod (A * x, 2);
    p = p + 1;
  end
end

function [s, per] = prbs_int (a, n, len)
  % whole-number state: bit 0 is s_t, bit n-1 is s_(t+n-1); starts at n ones
  full = 2 ^ n - 1;
  st = full;
  s = zeros (1, len);
  per = 0;
  for t = 1:len
    s(t) = bitand (st, 1);
    nb = bitxor (bitand (bitshift (st, -(n - a)), 1), bitand (st, 1));
    st = bitshift (st, -1) + nb * 2 ^ (n - 1);
    if (per == 0 && st == full)
      per = t;
    end
  end
end

function [lg, alog] = gf16_tables ()
  M = galois_matrix ([1 1 0 0 1]);
  alog = zeros (1, 15);
  x = [1; 0; 0; 0];
  for k = 0:14
    alog(k + 1) = to_int (fliplr (x'));
    x = mod (M * x, 2);
  end
  lg = -ones (1, 16);
  lg(alog + 1) = 0:14;
end

function c = gmul (a, b, lg, alog)
  if (a == 0 || b == 0)
    c = 0;
  else
    c = alog(mod (lg(a + 1) + lg(b + 1), 15) + 1);
  end
end

function s = gname (a, lg)
  if (a == 0)
    s = '0';
  else
    s = sprintf ('a^%d', lg(a + 1));
  end
end

function s = words4 (v)
  s = strjoin (cellstr (dec2bin (v, 4))', ' ');
end


% The opening register -----------------------------------------------------------

section ('The opening register, C(x) = 1 + x^3 + x^4, from s_0 .. s_3 = 1 0 0 0');
A4 = fib_matrix ([3 4], 4);
x0 = [1; 0; 0; 0];
s = fib_seq ([3 4], [1 0 0 0], 30);
same ('output s_0 .. s_14', bstr (s(1:15)), '100010011010111');
same ('output s_15 .. s_18', bstr (s(16:19)), '1000');
same ('period', num (return_time (A4, x0)), '15');
one = s(1:15);
same ('ones in one period', num (sum (one)), '8');
same ('zeros in one period', num (sum (one == 0)), '7');
st = zeros (16, 4);
x = x0;
for t = 1:16
  st(t, :) = fliplr (x');
  x = mod (A4 * x, 2);
end
names = cellstr (char (st + '0'));
same ('stage 1 .. 4 at t = 0 .. 3', strjoin (names(1:4)', ' '), '0001 1000 0100 0010');
same ('stage 1 .. 4 at t = 4 .. 7', strjoin (names(5:8)', ' '), '1001 1100 0110 1011');
same ('stage 1 .. 4 at t = 8 .. 11', strjoin (names(9:12)', ' '), '0101 1010 1101 1110');
same ('stage 1 .. 4 at t = 12 .. 15', strjoin (names(13:16)', ' '), '1111 0111 0011 0001');
same ('distinct states in one period', num (rows (unique (st(1:15, :), 'rows'))), '15');
require ('the all-zero state never appears', all (any (st, 2)));
[vals, lens] = runs_of (one);
same ('runs around the circle', num (numel (lens)), '8');
same ('runs of length 1, 2, 3, 4', jn (arrayfun (@(k) sum (lens == k), 1:4)), '4 2 1 1');
same ('longest run of zeros', num (max (lens(vals == 0))), '3');
same ('longest run of ones', num (max (lens(vals == 1))), '4');
W = zeros (15, 4);
for i = 0:3
  W(:, i + 1) = circshift (one(:), -i);
end
same ('distinct 4-bit windows of one period', num (rows (unique (W, 'rows'))), '15');


% The Galois register ------------------------------------------------------------

section ('The Galois register for p(x) = x^4 + x + 1, started at 0001');
M4 = galois_matrix ([1 1 0 0 1]);
g = zeros (30, 1);
x = [1; 0; 0; 0];
u = zeros (1, 30);
for t = 1:30
  g(t) = to_int (fliplr (x'));
  u(t) = x(4);
  x = mod (M4 * x, 2);
end
same ('states at t = 0 .. 4', words4 (g(1:5)), '0001 0010 0100 1000 0011');
same ('states at t = 5 .. 9', words4 (g(6:10)), '0110 1100 1011 0101 1010');
same ('states at t = 10 .. 14', words4 (g(11:15)), '0111 1110 1111 1101 1001');
same ('state at t = 15', words4 (g(16)), '0001');
ok = true;
for t = 0:14
  ok = ok && (to_int (prem ([1, zeros(1, t)], [1 0 0 1 1])) == g(t + 1));
end
require ('state t is alpha^t in GF(16) for t = 0 .. 14', ok);
same ('output u_0 .. u_14 (top stage)', bstr (u(1:15)), '000100110101111');
require ('u_t = u_(t-3) + u_(t-4) for t = 4 .. 29', isequal (u(5:30), mod (u(2:27) + u(1:26), 2)));
s31 = fib_seq ([3 4], [1 0 0 0], 31);
d = 0;
while (~isequal (u(1:15), s31(1 + d:15 + d)))
  d = d + 1;
end
same ('u_t equals s_(t+d) for d', num (d), '1');
same ('x^4 C(1/x) for C(x) = 1 + x^3 + x^4', ptext (fliplr ([1 0 0 1 1])), 'x^4 + x + 1');
same ('cycle lengths for x^4 + x^3 + 1', jn (cycles_of ([1 0 0 1 1])), '15');
same ('cycle lengths for x^4 + x + 1', jn (cycles_of ([1 1 0 0 1])), '15');


% Periods --------------------------------------------------------------------------

section ('Periods and the characteristic polynomial');
same ('cycle lengths for x^4 + x^3 + x^2 + x + 1', jn (cycles_of ([1 1 1 1 1])), '5 5 5');
same ('order of x modulo x^4 + x^3 + x^2 + x + 1', num (matrix_order (galois_matrix ([1 1 1 1 1]))), '5');
same ('(x + 1)(x^4 + x^3 + x^2 + x + 1)', ptext (mod (conv ([1 1], [1 1 1 1 1]), 2)), 'x^5 + 1');
same ('cycle lengths for x^4 + x^2 + 1', jn (cycles_of ([1 0 1 0 1])), '3 6 6');
same ('(x^2 + x + 1)^2', ptext (mod (conv ([1 1 1], [1 1 1]), 2)), 'x^4 + x^2 + 1');
[lens, cyc] = cycles_of ([1 0 1 0 1]);
short = [];
for i = 1:numel (cyc)
  if (numel (cyc{i}) == 3)
    short = cyc{i};
  end
end
[~, k] = min (short);
short = short([k:end, 1:k - 1]);
same ('the cycle of length 3 under x^4 + x^2 + 1', words4 (short), '0111 1110 1001');
ok = true;
for v = short
  ok = ok && ~any (prem (dec2bin (v, 4) - '0', [1 1 1]));
end
require ('each state on it is a multiple of x^2 + x + 1', ok);
same ('(x^6 + 1) mod (x^4 + x^2 + 1)', num (to_int (prem ([1 0 0 0 0 0 1], [1 0 1 0 1]))), '0');
same ('(x^3 + 1) mod (x^4 + x^2 + 1)', ptext (fliplr (prem ([1 0 0 1], [1 0 1 0 1]))), 'x^3 + 1');
counted = zeros (1, 8);
formula = zeros (1, 8);
for m = 1:8
  for low = 1:2:(2 ^ m - 1)
    p = [bitget(low, 1:m), 1];
    counted(m) = counted(m) + full_order (p);
  end
  n = 2 ^ m - 1;
  formula(m) = sum (gcd (1:n, n) == 1) / m;
end
same ('primitive polynomials of degree 1 .. 8, by trial', jn (counted), '1 1 2 2 6 6 18 16');
same ('phi(2^m - 1) / m for m = 1 .. 8', jn (formula), '1 1 2 2 6 6 18 16');


% Multiplying and dividing -----------------------------------------------------------

section ('Multiplying and dividing by g(x) = x^3 + x + 1');
gt = [1 0 1 1];                                   % top degree first
prod_hi = mod (conv ([1 1 1 1], gt), 2);
same ('multiplier output for u = 1111, highest first', bstr (prod_hi), '1101001');
same ('u(x) g(x)', ptext (fliplr (prod_hi)), 'x^6 + x^5 + x^3 + 1');
v = [1 1 0 1 1 0 0];
same ('dividend v(x)', ptext (fliplr (v)), 'x^6 + x^5 + x^3 + x^2');
regs = cell (1, 7);
fed = zeros (1, 7);
for k = 1:7
  r = prem (v(1:k), gt);
  regs{k} = bstr (r);
  if (k > 1)
    prev = prem (v(1:k - 1), gt);
    fed(k) = prev(1);
  end
end
same ('divider states after clocks 1 .. 7', strjoin (regs, ' '), '001 011 110 110 110 111 101');
same ('feedback bits at clocks 1 .. 7', bstr (fed), '0001111');
[q, r] = pdivide (v, gt);
same ('quotient, from the feedback at clocks 4 .. 7', bstr (fed(4:7)), bstr (q));
same ('quotient q(x)', ptext (fliplr (q)), 'x^3 + x^2 + x + 1');
same ('remainder left in the register', regs{7}, bstr (r));
same ('remainder r(x)', ptext (fliplr (r)), 'x^2 + 1');
back = mod (conv (gt, q), 2);
back(end - 2:end) = mod (back(end - 2:end) + r, 2);
require ('v(x) = g(x) q(x) + r(x)', isequal (back, v));
uu = [1 0 0 1];
enc = cell (1, 4);
for k = 1:4
  enc{k} = bstr (prem ([uu(1:k), 0 0 0], gt));
end
same ('encoder states for u = 1001 (u(x) = x^3 + 1)', strjoin (enc, ' '), '011 110 111 110');
par = prem ([uu, 0 0 0], gt);
same ('x^3 u(x) mod g(x)', ptext (fliplr (par)), 'x^2 + x');
cw = [uu, par];
same ('codeword, highest first', bstr (cw), '1001110');
same ('codeword mod g(x)', num (to_int (prem (cw, gt))), '0');
same ('plain divider on 1001000 ends with', bstr (prem ([1 0 0 1 0 0 0], gt)), '110');


% Maximal-length sequences -------------------------------------------------------------

section ('Maximal-length sequences, C(x) = 1 + x^3 + x^5 from five ones');
s5 = fib_seq ([3 5], ones (1, 5), 31);
same ('s_0 .. s_15', bstr (s5(1:16)), '1111100011011101');
same ('s_16 .. s_30', bstr (s5(17:31)), '010000100101100');
cs = fliplr ([1 0 0 1 0 1]);
same ('characteristic polynomial', ptext (cs), 'x^5 + x^2 + 1');
require ('x has order 31 modulo x^5 + x^2 + 1', matrix_order (galois_matrix (cs)) == 31);
same ('period', num (return_time (fib_matrix ([3 5], 5), ones (5, 1))), '31');
same ('ones', num (sum (s5)), '16');
same ('zeros', num (sum (s5 == 0)), '15');
W = zeros (31, 5);
for i = 0:4
  W(:, i + 1) = circshift (s5(:), -i);
end
same ('distinct 5-bit windows', num (rows (unique (W, 'rows'))), '31');
[vals, lens] = runs_of (s5);
same ('runs', num (numel (lens)), '16');
[z, o] = run_counts (s5, 5);
same ('runs of zeros of length 1 .. 5', jn (z), '4 2 1 1 0');
same ('runs of ones of length 1 .. 5', jn (o), '4 2 1 0 1');
pm = 1 - 2 * s5;
corr = arrayfun (@(tau) pm * circshift (pm, -tau)', 0:31);
same ('A(0)', num (corr(1)), '31');
same ('A(tau) for tau = 1 .. 30, distinct values', jn (unique (corr(2:31))), '-1');
same ('A(31)', num (corr(32)), '31');
SH = zeros (31, 31);
for k = 0:30
  SH(k + 1, :) = circshift (s5, -k);
end
hits = zeros (1, 30);
for tau = 1:30
  added = mod (s5 + circshift (s5, -tau), 2);
  hits(tau) = sum (all (SH == added, 2));
end
require ('s_t + s_(t+tau) is a shift of s for every tau = 1 .. 30', all (hits == 1));
o4 = fib_seq ([3 4], [1 0 0 0], 15);
added = mod (o4 + circshift (o4, -1), 2);
d = 0;
while (~isequal (added, circshift (o4, -d)))
  d = d + 1;
end
same ('degree 4: s_t + s_(t+1) = s_(t+d) for d', num (d), '4');
[lg, alog] = gf16_tables ();
same ('1 + alpha in GF(16)', gname (bitxor (1, alog(2)), lg), 'a^4');
added2 = mod (o4 + circshift (o4, -2), 2);
d2 = 0;
while (~isequal (added2, circshift (o4, -d2)))
  d2 = d2 + 1;
end
same ('degree 4: s_t + s_(t+2) = s_(t+d) for d', num (d2), '8');
same ('1 + alpha^2 in GF(16)', gname (bitxor (1, alog(3)), lg), 'a^8');
pr = {'PRBS9', 5, 9; 'PRBS11', 9, 11};
for i = 1:2
  n = pr{i, 3};
  [sq, ~] = prbs_int (pr{i, 2}, n, 2 ^ n - 1);
  [z, o] = run_counts (sq, n);
  pz = [2 .^ (n - 3:-1:0), 1, 0];
  po = [2 .^ (n - 3:-1:0), 0, 1];
  require (sprintf ('%s run counts match 2^(n-k-2), then 1 and 1', pr{i, 1}), isequal (z, pz) && isequal (o, po));
end
[s9, ~] = prbs_int (5, 9, 511);
[z9, o9] = run_counts (s9, 9);
same ('PRBS9 runs of length 1 .. 9, zeros', jn (z9), '64 32 16 8 4 2 1 1 0');
same ('PRBS9 runs of length 1 .. 9, ones', jn (o9), '64 32 16 8 4 2 1 0 1');
same ('PRBS9 runs in all', num (sum (z9) + sum (o9)), '256');


% Registers over GF(16) ----------------------------------------------------------------

section ('Registers over GF(16): Lambda(x) = 1 + a^12 x + a^13 x^2, errors at 3 and 10');
l1 = alog(13);
l2 = alog(14);
E = zeros (1, 15);
E(2) = alog(13);
for j = 3:15
  E(j) = bitxor (gmul (l1, E(j - 1), lg, alog), gmul (l2, E(j - 2), lg, alog));
end
gn = @(vv) strjoin (arrayfun (@(a) gname (a, lg), vv, 'UniformOutput', false), ' ');
same ('E_0 .. E_4 from the register', gn (E(1:5)), '0 a^12 a^9 a^7 a^3');
same ('E_5 .. E_9', gn (E(6:10)), 'a^10 a^14 a^7 a^6 a^11');
same ('E_10 .. E_14', gn (E(11:15)), 'a^5 a^11 a^13 a^13 a^14');
direct = arrayfun (@(j) bitxor (alog(mod (3 * j, 15) + 1), alog(mod (10 * j, 15) + 1)), 0:14);
require ('E_j = a^(3j) + a^(10j) for j = 0 .. 14', isequal (E, direct));
R1 = alog(mod (12 - (0:14), 15) + 1);
R2 = alog(mod (13 + 13 * (0:14), 15) + 1);
sums = bitxor (bitxor (1, R1), R2);
same ('R1 at i = 0 .. 3', words4 (R1(1:4)), '1111 1110 0111 1010');
same ('R2 at i = 0 .. 3', words4 (R2(1:4)), '1101 1110 1010 1011');
same ('sums at i = 0 .. 4', words4 (sums(1:5)), '0011 0001 1100 0000 0010');
same ('sums at i = 5 .. 9', words4 (sums(6:10)), '0010 1111 1110 1101 1110');
same ('sums at i = 10 .. 14', words4 (sums(11:15)), '0000 1111 0011 1100 1101');
same ('positions where the sum is zero', jn (find (sums == 0) - 1), '3 10');
same ('a^12 times a^14', gname (gmul (alog(13), alog(15), lg, alog), lg), 'a^11');
same ('a^3 + 1 as a power of a, the inverse of a', gname (bitxor (alog(4), 1), lg), 'a^14');
ok14 = true;
ok13 = true;
for b = 0:15
  bt = bitand (bitshift (b, -(0:3)), 1);          % bt(k + 1) is bit k
  w14 = bt(1) * 8 + bt(4) * 4 + bt(3) * 2 + mod (bt(2) + bt(1), 2);
  w13 = mod (bt(2) + bt(1), 2) * 8 + bt(1) * 4 + bt(4) * 2 + mod (bt(3) + bt(2) + bt(1), 2);
  ok14 = ok14 && (w14 == gmul (b, alog(15), lg, alog));
  ok13 = ok13 && (w13 == gmul (b, alog(14), lg, alog));
end
require ('times a^14 is the wiring b0, b3, b2, b1 + b0 on all 16 words', ok14);
require ('times a^13 is the wiring b1 + b0, b0, b3, b2 + b1 + b0 on all 16 words', ok13);


% Scramblers -------------------------------------------------------------------------------

section ('Scramblers');
% the scrambler divides: y_t = d_t + y_(t-2) + y_(t-3); the row y carries
% y_(-3), y_(-2), y_(-1) in its first three places
data = zeros (1, 12);
y = [1 0 1, zeros(1, 12)];                     % y_(-3) = 1, y_(-2) = 0, y_(-1) = 1
for t = 4:15
  y(t) = mod (data(t - 3) + y(t - 2) + y(t - 3), 2);
end
sent = y(4:15);
same ('S(x) = 1 + x^2 + x^3, seed 101, twelve zeros in', bstr (sent), '110010111001');
p = 1;
while (~isequal (sent(1:end - p), sent(1 + p:end)))
  p = p + 1;
end
same ('period of the scrambled zeros', num (p), '7');
% the descrambler multiplies: d = y * (1 + x^2 + x^3), a convolution
desc = @(rx, pre) mod (conv ([pre, rx], [1 0 1 1])(4:3 + numel (rx)), 2);
got = desc (sent, [0 0 0]);
same ('descrambled from a wrong start 000', bstr (got), '111000000000');
t0 = find (arrayfun (@(t) isequal (got(t:end), data(t:end)), 1:12), 1) - 1;
same ('first position from which every bit is right', num (t0), '3');
hit = sent;
hit(6) = 1 - hit(6);
got = desc (hit, [1 0 1]);
same ('one channel error at 5 damages positions', jn (find (got ~= data) - 1), '5 7 8');
ld = fib_seq ([3 4], [1 0 0 0], 200);
[sd, ~] = prbs_int (5, 9, 43);                 % y_(-1), y_(-2), ..., y_(-43)
y43 = [fliplr(sd), zeros(1, 200)];
for t = 44:243
  y43(t) = mod (ld(t - 43) + y43(t - 43), 2);
end
sent43 = y43(44:243);
d43 = @(rx, pre) mod ([pre, rx](44:43 + numel (rx)) + [pre, rx](1:numel (rx)), 2);
got = d43 (sent43, zeros (1, 43));
require ('x^43 + 1 from a wrong start: every bit from 43 on is right', isequal (got(44:200), ld(44:200)));
require ('first 43 bits are wrong exactly where the seed holds a one', isequal (got(1:43) ~= ld(1:43), fliplr (sd) == 1));
hit = sent43;
hit(101) = 1 - hit(101);
got = d43 (hit, fliplr (sd));
same ('x^43 + 1, one channel error at 100 damages', jn (find (got ~= ld) - 1), '100 143');
ks = fib_seq ([3 4], [1 1 1 1], 8);
same ('additive: register 1 + x^3 + x^4 reset to 1111 gives', bstr (ks), '11110001');
frame = ones (1, 8);
sent8 = xor (frame, ks);
same ('eight ones scrambled', bstr (sent8), '00001110');
hit = sent8;
hit(3) = ~hit(3);
same ('additive, one channel error at 2 damages', jn (find (xor (hit, ks) ~= frame) - 1), '2');


% ITU-T O.150 patterns ---------------------------------------------------------------------

section ('ITU-T O.150 patterns');
pats = {'PRBS9', 5, 9, '7 73', 'x^9 + x^4 + 1', '511';
        'PRBS11', 9, 11, '23 89', 'x^11 + x^2 + 1', '2047';
        'PRBS15', 14, 15, '7 31 151', 'x^15 + x + 1', '32767';
        'PRBS20', 3, 20, '3 5 11 31 41', 'x^20 + x^17 + 1', '1048575';
        'PRBS23', 18, 23, '47 178481', 'x^23 + x^5 + 1', '8388607';
        'PRBS29', 27, 29, '233 1103 2089', 'x^29 + x^2 + 1', '536870911';
        'PRBS31', 28, 31, '2147483647', 'x^31 + x^3 + 1', '2147483647'};
for i = 1:rows (pats)
  [name, a, n] = pats{i, 1:3};
  cp = zeros (1, n + 1);
  cp([1, n - a + 1, n + 1]) = 1;                % constant term up
  same (sprintf ('%s characteristic polynomial', name), ptext (cp), pats{i, 5});
  same (sprintf ('%s prime factors of 2^%d - 1', name, n), jn (unique (factor (2 ^ n - 1))), pats{i, 4});
  require (sprintf ('%s: x has order 2^%d - 1, so the polynomial is primitive', name, n), full_order (cp));
  same (sprintf ('%s period', name), sprintf ('%.0f', 2 ^ n - 1), pats{i, 6});
end
for i = 1:3
  [name, a, n] = pats{i, 1:3};
  [sq, per] = prbs_int (a, n, 2 ^ n - 1);
  require (sprintf ('%s simulated period is 2^%d - 1', name, n), per == 2 ^ n - 1);
  [vals, lens] = runs_of (sq);
  same (sprintf ('%s longest run of zeros, non-inverted', name), num (max (lens(vals == 0))), num (n - 1));
  same (sprintf ('%s longest run of ones, non-inverted', name), num (max (lens(vals == 1))), num (n));
end
same ('PRBS9 from nine ones, s_0 .. s_19', bstr (s9(1:20)), '11111111100000111101');
rx = s9(1:40);
rx(21) = 1 - rx(21);
chk = mod (rx(10:40) + rx(5:35) + rx(1:31), 2);
same ('checker r_t + r_(t-5) + r_(t-9), ones at t =', jn (find (chk) + 8), '20 25 29');
same ('PRBS9 compared with itself one bit out of step, errors', num (sum (xor (s9, circshift (s9, -1)))), '256');
g9 = [1 0 0 0 0 1 0 0 0 1];
xp = @(e) ptext (fliplr (prem ([1, zeros(1, e)], g9)));
red = @(es) strjoin (arrayfun (xp, es, 'UniformOutput', false), ' | ');
same ('PRBS9: x^9 .. x^11 mod x^9 + x^4 + 1', red ([9 10 11]), 'x^4 + 1 | x^5 + x | x^6 + x^2');
same ('PRBS9: x^12 .. x^14', red ([12 13 14]), 'x^7 + x^3 | x^8 + x^4 | x^5 + x^4 + 1');
same ('PRBS9: x^16, x^32, x^64', red ([16 32 64]), 'x^7 + x^6 + x^2 | x^7 + x^5 + x^3 + 1 | x^6 + x^4 + x');
same ('PRBS9: x^128, x^256, x^512', red ([128 256 512]), 'x^8 + x^7 + x^3 + x^2 | x^7 + x^5 + x^2 + 1 | x');
same ('PRBS9: x^7 and x^73', red ([7 73]), 'x^7 | x^8 + x^6 + x^4');
same ('PRBS9: x^511', red (511), '1');

printf ('\nAll chapter 40 numbers reproduced.\n');
