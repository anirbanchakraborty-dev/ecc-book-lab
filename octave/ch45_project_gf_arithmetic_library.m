% Reproduce every number in chapter 45 of Error Correction Coding,
% "Project: GF Arithmetic Library", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch45_project_gf_arithmetic_library.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch45_project_gf_arithmetic_library.py and prints the same lines,
% which tools/compare-routes.sh checks.
%
% The chapter builds a SystemVerilog library for GF(2^m) whose parameters are
% the size m and the field polynomial p(x): a multiplier in a matrix form and
% a schoolbook form, a squarer, a multiplier by a fixed constant and an
% Itoh-Tsujii inverter. This script recomputes the gate counts of each part
% before synthesis, the steps of the inverter, the values of FIPS 197 the
% chapter checks, the vectors two planted faults disturb, the arithmetic of
% random testing and the cost of exhaustive testing, then reads the bench and
% formal records in data/ch45/ and checks every count, verdict and time the
% chapter quotes. Each check prints the value computed here beside the value
% the chapter states, and the program stops with exit status 1 at the first
% pair that disagrees.
%
% A field element is a whole number whose bit k is the coefficient of x^k.
% Octave reads 0x1F as an unsigned integer type rather than a double, so the
% hexadecimal constants are written through hex2dec. The checks over every
% pair of a byte field run on whole arrays of doubles. The structural counts
% for GF(2^32) need powers of x up to x^62, past the 53 bits a double holds
% exactly, so those few run one value at a time in uint64.

1;


% Printing --------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', double (v));
end

function s = hx (v)
  s = sprintf ('0x%02X', v);
end

function s = row (v)
  s = strjoin (arrayfun (@(x) sprintf ('%02X', x), v(:)', 'UniformOutput', false), ' ');
end

function s = jn (v)
  s = strjoin (arrayfun (@(x) sprintf ('%d', x), double (v(:)'), 'UniformOutput', false), ' ');
end

function s = binrow (v, m)
  s = strjoin (arrayfun (@(x) dec2bin (x, m), v(:)', 'UniformOutput', false), ' ');
end

% A decimal with at most `places` digits after the point and no trailing zeros.
function s = dec (v, places)
  if (nargin < 2)
    places = 5;
  end
  s = sprintf ('%.*f', places, v);
  if (any (s == '.'))
    s = regexprep (s, '0+$', '');
    s = regexprep (s, '\.$', '');
  end
end

% 2^k written out in decimal, by doubling a column of digits, for k past 53.
function s = pow2str (k)
  d = 1;
  for i = 1:k
    d = 2 * d;
    carry = 0;
    for j = numel (d):-1:1
      t = d(j) + carry;
      d(j) = mod (t, 10);
      carry = floor (t / 10);
    end
    if (carry > 0)
      d = [carry, d];
    end
  end
  s = char ('0' + d);
end

function same (label, c, s)
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, cond)
  if (cond)
    w = 'holds';
  else
    w = 'FAILS';
  end
  printf ('  %-62s %s\n', label, w);
  if (~cond)
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

function s = yesno (b)
  if (b)
    s = 'yes';
  else
    s = 'no';
  end
end


% Polynomials over GF(2) as doubles, on whole arrays --------------------------

function d = deg (a)
  [~, e] = log2 (a);
  d = e - 1;
end

function w = weight (v)
  w = sum (dec2bin (v) == '1', 2)';
end

function r = clmul (a, b)
  r = zeros (size (a .* b));
  i = 0;
  while (any (b(:) >= 2^i))
    r = bitxor (r, (a * 2^i) .* bitand (floor (b / 2^i), 1));
    i = i + 1;
  end
end

function a = polymod (a, p)
  d = deg (p);
  top = deg (max (a(:)));
  for k = top:-1:d
    a = bitxor (a, (p * 2^(k - d)) .* bitand (floor (a / 2^k), 1));
  end
end

function r = mulmod (a, b, p)
  r = polymod (clmul (a, b), p);
end

function r = power (a, e, p)
  r = ones (size (a));
  base = a;
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mulmod (r, base, p);
    end
    base = mulmod (base, base, p);
    e = floor (e / 2);
  end
end

function v = times_x (v, p)
  v = 2 * v;
  if (bitand (v, 2^deg (p)))
    v = bitxor (v, p);
  end
end

% The inverse by the extended Euclidean algorithm on polynomials, 0 for a = 0.
function u = inverse_euclid (a, p)
  if (a == 0)
    u = 0;
    return;
  end
  r0 = p;
  r1 = a;
  u0 = 0;
  u1 = 1;
  while (r1 ~= 1)
    s = deg (r0) - deg (r1);
    if (s < 0)
      [r0, r1] = deal (r1, r0);
      [u0, u1] = deal (u1, u0);
      continue;
    end
    r0 = bitxor (r0, r1 * 2^s);
    u0 = bitxor (u0, u1 * 2^s);
  end
  u = polymod (u1, p);
end


% The same in uint64, one value at a time, for GF(2^32) -----------------------

function d = deg64 (v)
  v = uint64 (v);
  d = -1;
  while (v > 0)
    v = bitshift (v, -1);
    d = d + 1;
  end
end

function w = weight64 (v)
  v = uint64 (v);
  w = 0;
  while (v > 0)
    w = w + double (bitand (v, uint64 (1)));
    v = bitshift (v, -1);
  end
end

function r = clmul64 (a, b)
  a = uint64 (a);
  b = uint64 (b);
  r = uint64 (0);
  j = 0;
  while (b > 0)
    if (bitand (b, uint64 (1)))
      r = bitxor (r, bitshift (a, j));
    end
    b = bitshift (b, -1);
    j = j + 1;
  end
end

function d = polymod64 (d, p)
  d = uint64 (d);
  p = uint64 (p);
  dp = deg64 (p);
  k = deg64 (d);
  while (k >= dp)
    d = bitxor (d, bitshift (p, k - dp));
    k = deg64 (d);
  end
end

function r = mulmod64 (a, b, p)
  r = polymod64 (clmul64 (a, b), p);
end

function a = polygcd64 (a, b)
  a = uint64 (a);
  b = uint64 (b);
  while (b > 0)
    [a, b] = deal (b, polymod64 (a, b));
  end
end

% x^(2^k) mod p(x), by squaring x k times.
function v = x_to_2_to (k, p)
  v = uint64 (2);
  for i = 1:k
    v = mulmod64 (v, v, p);
  end
end

% Rabin's test: p(x) of degree n is irreducible exactly when x^(2^n) = x
% mod p(x) and, for every prime r dividing n, x^(2^(n/r)) - x shares no
% factor with p(x).
function ok = rabin (p)
  n = deg64 (p);
  ok = x_to_2_to (n, p) == 2;
  for r = unique (factor (n))
    ok = ok && polygcd64 (p, bitxor (x_to_2_to (n / r, p), uint64 (2))) == 1;
  end
end


% Gate counts before synthesis ------------------------------------------------

% The matrix multiplier as hdl/gf/gf_mul.sv builds it: m - 1 steps from one
% column to the next, each adding the top bit into the positions 1 to m - 1
% where p(x) has a term, and m rows that each sum m products.
function x = matrix_xor (p)
  m = deg64 (p);
  x = (m - 1) * weight64 (bitand (uint64 (p), uint64 (2^m - 2))) + m * (m - 1);
end

function w = reduction_ones (p)
  m = deg64 (p);
  w = zeros (1, m - 1);
  for k = m:2 * m - 2
    w(k - m + 1) = weight64 (polymod64 (bitshift (uint64 (1), k), p));
  end
end

function x = school_xor (p)
  m = deg64 (p);
  x = (m - 1) * (m - 1) + sum (reduction_ones (p));
end

% The rows of an m-by-m bit matrix from its columns, each row a mask over the
% inputs.
function r = rows_of (cols, m)
  r = zeros (1, m);
  for i = 0:m - 1
    for j = 0:m - 1
      r(i + 1) = r(i + 1) + double (bitand (bitshift (uint64 (cols(j + 1)), -i), uint64 (1))) * 2^j;
    end
  end
end

function r = square_rows (p)
  m = deg64 (p);
  cols = zeros (1, m, 'uint64');
  for j = 0:m - 1
    cols(j + 1) = polymod64 (bitshift (uint64 (1), 2 * j), p);
  end
  r = rows_of (cols, m);
end

function r = constant_rows (g, p)
  m = deg (p);
  r = rows_of (mulmod (g, 2.^(0:m - 1), p), m);
end

function c = naive_cost (rows)
  c = sum (max (weight (rows) - 1, 0));
end

% The greedy sharing pass of GF Multiplier Architectures: repeatedly compute
% the pair of signals that appears together in the most rows and replace the
% pair by its sum in those rows, ties going to the pair whose first and then
% second signal was made earliest, then sum what is left. R(i, s) says
% whether signal s is still a term of row i, and R' * R counts the rows each
% pair shares.
function cost = greedy_cost (r, m)
  nr = numel (r);
  R = false (nr, m + sum (weight (r)));
  for i = 1:nr
    for k = 0:m - 1
      R(i, k + 1) = bitand (r(i), 2^k) > 0;
    end
  end
  signals = m;
  made = 0;
  while (true)
    A = double (R(:, 1:signals));
    C = triu (A' * A, 1);
    best = max (C(:));
    if (best <= 1)
      break;
    end
    [s_, t_] = find (C == best);
    st = sortrows ([s_, t_]);
    s = st(1, 1);
    t = st(1, 2);
    both = R(:, s) & R(:, t);
    R(both, s) = false;
    R(both, t) = false;
    R(both, signals + 1) = true;
    signals = signals + 1;
    made = made + 1;
  end
  cost = made + sum (max (sum (R, 2) - 1, 0));
end


% The inverter ----------------------------------------------------------------

% The exponents k of the chain g_k = a^(2^k - 1) for size m, and its
% multiplications and squarings. The bits of n = m - 1 are read from the top:
% each bit below the top doubles k, and a bit equal to 1 then adds one.
function [ks, muls, sqrs] = chain_steps (m)
  n = m - 1;
  nb = numel (dec2bin (n));
  k = 1;
  ks = 1;
  muls = 0;
  sqrs = 0;
  for i = nb - 2:-1:0
    sqrs = sqrs + k;
    muls = muls + 1;
    k = 2 * k;
    ks(end + 1) = k;
    if (bitand (n, 2^i))
      sqrs = sqrs + 1;
      muls = muls + 1;
      k = k + 1;
      ks(end + 1) = k;
    end
  end
  sqrs = sqrs + 1;
end

% The inverter of hdl/gf/gf_inv.sv on a whole array a: g_2k = (g_k)^(2^k) g_k
% and g_(k+1) = (g_k)^2 a, then the inverse (g_n)^2. vals holds g_k for the
% first element of a at each step.
function [inv, vals] = itoh_tsujii (a, p)
  n = deg (p) - 1;
  nb = numel (dec2bin (n));
  g = a;
  k = 1;
  vals = a(1);
  for i = nb - 2:-1:0
    t = g;
    for j = 1:k
      t = mulmod (t, t, p);
    end
    g = mulmod (t, g, p);
    k = 2 * k;
    vals(end + 1) = g(1);
    if (bitand (n, 2^i))
      g = mulmod (mulmod (g, g, p), a, p);
      k = k + 1;
      vals(end + 1) = g(1);
    end
  end
  inv = mulmod (g, g, p);
end

function [mu, sq] = chain_counts (m)
  n = m - 1;
  mu = numel (dec2bin (n)) - 1 + weight (n) - 1;
  sq = m - 1;
end

function b = zero_branch (m)
  n = m - 1;
  b = weight (n) < numel (dec2bin (n));
end


% The fields ------------------------------------------------------------------

function [names, ms, ps, gs] = fields ()
  names = {'gf16', 'gf32', 'aes', 'raid6'};
  ms = [4, 5, 8, 8];
  ps = [hex2dec('13'), hex2dec('25'), hex2dec('11B'), hex2dec('11D')];
  gs = [9, 2, 2, 2];
end

function [names, ms, ps] = wide ()
  names = {'wide16', 'wide32'};
  ms = [16, 32];
  ps = [hex2dec('1100B'), hex2dec('10000008D')];
end

function v = P_AES ()
  v = hex2dec ('11B');
end

function v = P_RAID ()
  v = hex2dec ('11D');
end

function d = load_json (name)
  here = fileparts (mfilename ('fullpath'));
  lab = fileparts (here);
  d = jsondecode (fileread (fullfile (lab, 'data', 'ch45', name)));
end


% The checks ------------------------------------------------------------------

function check_fields ()
  section ('The fields of the library');
  [n1, m1, p1] = fields ();
  [n2, m2, p2] = wide ();
  names = [n1, n2];
  ms = [m1, m2];
  ps = [p1, p2];
  stated = [3, 3, 5, 5, 5, 5];
  for i = 1:6
    same (sprintf ('%s: degree of p(x) = 0x%X', names{i}, ps(i)), num (deg64 (ps(i))), num (ms(i)));
    same (sprintf ('%s: terms in p(x)', names{i}), num (weight64 (ps(i))), num (stated(i)));
    require (sprintf ('%s: p(x) irreducible by Rabin''s test', names{i}), rabin (ps(i)));
  end
  same ('elements of GF(2^4)', num (2^4), '16');
  same ('elements of GF(2^32)', num (2^32), '4294967296');
end

function check_multipliers ()
  section ('Multiplying two ways');
  p = hex2dec ('13');
  a = 13;
  b = 6;
  cols = a;
  for j = 1:3
    cols(end + 1) = times_x (cols(end), p);
  end
  same ('GF(2^4): columns x^j a for a = 1101', binrow (cols, 4), '1101 1001 0001 0010');
  c = 0;
  for j = 0:3
    if (bitand (b, 2^j))
      c = bitxor (c, cols(j + 1));
    end
  end
  same ('GF(2^4): product of 1101 and 0110 by the columns', dec2bin (c, 4), '1000');
  same ('GF(2^4): the carry-less product of 1101 and 0110', dec2bin (clmul (a, b), 7), '0101110');
  same ('GF(2^4): the same product reduced by long division', dec2bin (mulmod (a, b, p), 4), '1000');
  same ('GF(2^4): product of 1101 and 1011, the example in gf_mul.sv', dec2bin (mulmod (a, 11, p), 4), '0110');
  [n1, m1, p1] = fields ();
  [n2, m2, p2] = wide ();
  names = [n1, n2];
  ms = [m1, m2];
  ps = [p1, p2];
  st_and = {'16', '25', '64', '64', '256', '1024'};
  st_mx = {'15', '24', '77', '77', '285', '1085'};
  st_sx = {'15', '25', '78', '77', '340', '1104'};
  st_ones = {'2 2 2', '2 2 2 3', '4 4 4 4 5 4 4', '4 4 4 4 5 4 3', '', ''};
  for i = 1:6
    m = ms(i);
    p = ps(i);
    w = weight64 (p);
    same (sprintf ('%s: AND gates of either multiplier', names{i}), num (m * m), st_and{i});
    same (sprintf ('%s: XOR gates, matrix form', names{i}), num (matrix_xor (p)), st_mx{i});
    require (sprintf ('%s: matrix count equals (m - 1)(m + w - 2)', names{i}), ...
             matrix_xor (p) == (m - 1) * (m + w - 2));
    same (sprintf ('%s: XOR gates, schoolbook and reduction', names{i}), num (school_xor (p)), st_sx{i});
    if (~isempty (st_ones{i}))
      same (sprintf ('%s: ones in x^k mod p(x), k = m to 2m - 2', names{i}), jn (reduction_ones (p)), st_ones{i});
    end
  end
  same ('schoolbook product XOR gates at m = 8', num (7 * 7), '49');
  same ('wide16: reduction XOR gates', num (sum (reduction_ones (hex2dec ('1100B')))), '115');
  same ('FIPS 197: {57}{83}', hx (mulmod (hex2dec ('57'), hex2dec ('83'), P_AES ())), '0xC1');
  same ('FIPS 197: {57}{13}', hx (mulmod (hex2dec ('57'), hex2dec ('13'), P_AES ())), '0xFE');
end

function check_linear ()
  section ('Squaring and constant multiplication');
  same ('GF(2^4): squarer rows c0 c1 c2 c3 as masks over a3..a0', binrow (square_rows (hex2dec ('13')), 4), ...
        '0101 0100 1010 1000');
  [n1, m1, p1, g1] = fields ();
  [n2, m2, p2] = wide ();
  names = [n1, n2(1)];
  ms = [m1, m2(1)];
  ps = [p1, p2(1)];
  st = [6, 2, 2; 8, 3, 3; 21, 13, 10; 20, 12, 10; 71, 55, 26];
  for i = 1:5
    r = square_rows (ps(i));
    same (sprintf ('%s: ones in the squaring matrix', names{i}), num (sum (weight (r))), num (st(i, 1)));
    same (sprintf ('%s: squarer XOR gates, row by row', names{i}), num (naive_cost (r)), num (st(i, 2)));
    same (sprintf ('%s: squarer XOR gates, greedy sharing', names{i}), num (greedy_cost (r, ms(i))), num (st(i, 3)));
  end
  same ('wide32: squarer XOR gates, row by row', num (naive_cost (square_rows (p2(2)))), '57');
  st_c = [1, 1, 3, 3];
  for i = 1:4
    same (sprintf ('%s: XOR gates to multiply by %s', n1{i}, hx (g1(i))), ...
          num (naive_cost (constant_rows (g1(i), p1(i)))), num (st_c(i)));
  end
  p = hex2dec ('13');
  same ('GF(2^4): rows of multiplication by 1001', binrow (constant_rows (9, p), 4), '0011 0100 1000 0001');
  same ('GF(2^4): 1001 is x^14', dec2bin (power (2, 14, p), 4), '1001');
  same ('GF(2^4): x times 1001', dec2bin (mulmod (2, 9, p), 4), '0001');
  same ('wide16: XOR gates to multiply by 0x0002', num (naive_cost (constant_rows (2, hex2dec ('1100B')))), '3');
  same ('wide32: XOR gates to multiply by 0x00000002', num (naive_cost (constant_rows (2, hex2dec ('10000008D')))), '3');
  same ('aes: XOR gates to multiply by 0x03', num (naive_cost (constant_rows (3, P_AES ()))), '11');
end

function check_inverter ()
  section ('The inverter');
  mlist = [4, 5, 8, 10, 16, 32];
  st_ks = {'1 2 3', '1 2 4', '1 2 3 6 7', '1 2 4 8 9', '1 2 3 6 7 14 15', '1 2 3 6 7 14 15 30 31'};
  st_mu = [2, 2, 4, 4, 6, 8];
  st_sq = [3, 4, 7, 9, 15, 31];
  st_fe = [2, 3, 6, 8, 14, 30];
  for i = 1:numel (mlist)
    m = mlist(i);
    [ks, muls, sqrs] = chain_steps (m);
    same (sprintf ('m = %d: exponents k of the chain', m), jn (ks), st_ks{i});
    same (sprintf ('m = %d: multiplications', m), num (muls), num (st_mu(i)));
    same (sprintf ('m = %d: squarings', m), num (sqrs), num (st_sq(i)));
    [mu, sq] = chain_counts (m);
    require (sprintf ('m = %d: counts match floor(log2 n) + wt(n) - 1 and m - 1', m), mu == muls && sq == sqrs);
    same (sprintf ('m = %d: multiplications by Fermat''s a^(2^m - 2)', m), num (m - 2), num (st_fe(i)));
  end
  [inv, vals] = itoh_tsujii (hex2dec ('53'), P_AES ());
  same ('aes: g_1 g_2 g_3 g_6 g_7 for a = 0x53', row (vals), '53 C3 9E 42 8C');
  same ('aes: inverse of 0x53', hx (inv), '0xCA');
  same ('aes: 0x53 times 0xCA', hx (mulmod (hex2dec ('53'), hex2dec ('CA'), P_AES ())), '0x01');
  same ('aes: inverse of 0x00 by the chain', hx (itoh_tsujii (0, P_AES ())), '0x00');
  [names, ms, ps] = fields ();
  for i = 1:4
    a = 0:2^ms(i) - 1;
    e = arrayfun (@(x) inverse_euclid (x, ps(i)), a);
    ok = isequal (itoh_tsujii (a, ps(i)), e) && isequal (power (a, 2^ms(i) - 2, ps(i)), e);
    require (sprintf ('%s: chain, Euclid and Fermat agree on every element', names{i}), ok);
  end
  st_bin = {'11', '100', '111', '1001', '1111', '11111'};
  st_reach = {'no', 'yes', 'no', 'yes', 'no', 'no'};
  for i = 1:numel (mlist)
    m = mlist(i);
    same (sprintf ('m = %d: n = m - 1 in binary', m), dec2bin (m - 1), st_bin{i});
    same (sprintf ('m = %d: a step with no add-one is built', m), yesno (zero_branch (m)), st_reach{i});
  end
  st_gates = [32, 36; 50, 60; 256, 399; 256, 392];
  for i = 1:4
    [mu, sq] = chain_counts (ms(i));
    same (sprintf ('%s: inverter AND gates', names{i}), num (mu * ms(i) * ms(i)), num (st_gates(i, 1)));
    same (sprintf ('%s: inverter XOR gates, row by row', names{i}), ...
          num (mu * matrix_xor (ps(i)) + sq * naive_cost (square_rows (ps(i)))), num (st_gates(i, 2)));
  end
  same ('aes: inverter XOR gates with the 10-gate squarer', ...
        num (4 * matrix_xor (P_AES ()) + 7 * greedy_cost (square_rows (P_AES ()), 8)), '378');
end

function check_vectors ()
  section ('The vectors the model writes');
  [names, ms] = fields ();
  st = [304, 1120, 66304, 66304];
  for i = 1:4
    same (sprintf ('%s: products, squares, constant products and inverses', names{i}), ...
          num (2^(2 * ms(i)) + 3 * 2^ms(i)), num (st(i)));
  end
end

function check_faults ()
  section ('Two faults the bench must catch');
  [A, B] = meshgrid (0:255, 0:255);
  C = clmul (A, B);
  good = polymod (C, P_AES ());
  bad = polymod (bitxor (C, bitand (bitand (A, B), 1)), P_AES ());
  bug = sum (bad(:) ~= good(:));
  same ('aes: products the dropped a0 b0 term changes', num (bug), '16384');
  same ('aes: as a fraction of 65,536', dec (bug / 65536, 4), '0.25');
  other = polymod (C, P_RAID ());
  differ = sum (good(:) ~= other(:));
  agree = good == other;
  no_reduction = C < 256;
  same ('0x11B against 0x11D: products that differ', num (differ), '63232');
  same ('0x11B against 0x11D: products that agree', num (sum (agree(:))), '2304');
  same ('pairs whose carry-less product is below x^8', num (sum (no_reduction(:))), '2304');
  require ('every agreeing pair is one that needs no reduction', isequal (agree, no_reduction));
  s = 0:7;
  same ('pairs of nonzero a, b with deg a + deg b at most 7', num (sum ((s + 1) .* 2.^s)), '1793');
  same ('pairs with a = 0 or b = 0', num (256 + 256 - 1), '511');
  a = 0:255;
  same ('0x11B against 0x11D: squares that differ', ...
        num (sum (mulmod (a, a, P_AES ()) ~= mulmod (a, a, P_RAID ()))), '240');
  same ('0x11B against 0x11D: products by 0x02 that differ', ...
        num (sum (mulmod (a, 2, P_AES ()) ~= mulmod (a, 2, P_RAID ()))), '128');
  ia = arrayfun (@(x) inverse_euclid (x, P_AES ()), a);
  ir = arrayfun (@(x) inverse_euclid (x, P_RAID ()), a);
  same ('0x11B against 0x11D: inverses that differ', num (sum (ia ~= ir)), '254');
  same ('0x11B: elements failing a times inv(a) = 1', ...
        num (sum (mulmod (a(2:end), ia(2:end), P_AES ()) ~= 1)), '0');
  same ('0x57 times 0x83 reduced by 0x11D', hx (mulmod (hex2dec ('57'), hex2dec ('83'), P_RAID ())), '0x31');
  same ('0x05 times 0x07 by either polynomial', [hx(mulmod (5, 7, P_AES ())), ' ', hx(mulmod (5, 7, P_RAID ()))], ...
        '0x1B 0x1B');
end

function check_random ()
  section ('Why a random sample is not enough');
  n = ceil (log (1e-6) / log (0.75));
  same ('draws to miss the a0 b0 fault with chance below 10^-6', num (n), '49');
  same ('chance of missing it in 48 draws, times 10^6', dec (0.75^48 * 1e6, 3), '1.007');
  same ('chance of missing it in 49 draws, times 10^6', dec (0.75^49 * 1e6, 3), '0.755');
  one = ceil (log (0.01) / log1p (-2^-16));
  same ('draws to find a one-pair fault with chance 0.99, m = 8', num (one), '301803');
  same ('as a multiple of the 65,536 exhaustive pairs', dec (one / 65536, 2), '4.61');
  same ('chance 65,536 random draws find a one-pair fault', dec (1 - (1 - 2^-16)^65536, 3), '0.632');
  zero = ceil (log (0.01) / log1p (-1 / 256));
  same ('draws to test inv(0) with chance 0.99', num (zero), '1177');
  same ('as a multiple of the 256 elements', dec (zero / 256, 2), '4.6');
  same ('zeros after the point in 0.75^10000', num (floor (-10000 * log10 (0.75))), '1249');
  same ('chance 10,000 random draws find a one-pair fault', dec (1 - (1 - 2^-16)^10000, 2), '0.14');
end

function check_bench ()
  section ('The bench, from data/ch45/gf_bench.json');
  bench = load_json ('gf_bench.json');
  runs = bench.runs;
  keys = {'mul_matrix_bad', 'mul_school_bad', 'sqr_bad', 'cmul_bad', 'inv_bad', 'inv_check_bad'};
  names = {'gf16', 'gf32', 'aes', 'raid6', 'aes_bug', 'wrong_poly'};
  st_m = [4, 5, 8, 8, 8, 8];
  st_p = {'13', '25', '11B', '11D', '11B', '11B'};
  st_pairs = [256, 1024, 65536, 65536, 65536, 65536];
  st_elems = [16, 32, 256, 256, 256, 256];
  st_bad = {'0 0 0 0 0 0', '0 0 0 0 0 0', '0 0 0 0 0 0', '0 0 0 0 0 0', '0 16384 0 0 0 0', ...
            '63232 63232 240 128 254 0'};
  for i = 1:6
    r = runs.(names{i});
    same (sprintf ('%s: m and p(x)', names{i}), sprintf ('%d %X', r.m, r.poly), sprintf ('%d %s', st_m(i), st_p{i}));
    same (sprintf ('%s: pairs and elements checked', names{i}), sprintf ('%d %d', r.counts.pairs, r.counts.elems), ...
          sprintf ('%d %d', st_pairs(i), st_elems(i)));
    v = cellfun (@(k) r.counts.(k), keys);
    same (sprintf ('%s: mismatches, mul mul_school sqr cmul inv inv_check', names{i}), jn (v), st_bad{i});
  end
  same ('wrong_poly: vectors written for', sprintf ('%X', runs.wrong_poly.checked_against), '11D');
  same ('aes: seconds to check every pair and element', dec (runs.aes.seconds, 3), '0.054');
  for name = {'wide16', 'wide32'}
    r = runs.(name{1});
    same (sprintf ('%s: values of a and of b sampled', name{1}), sprintf ('%d %d', r.slice_a, r.span_b), '256 65536');
    same (sprintf ('%s: pairs checked', name{1}), num (r.counts.pairs), '16777216');
    same (sprintf ('%s: mismatches, matrix against schoolbook and a inv(a)', name{1}), ...
          sprintf ('%d %d', r.counts.mul_school_bad, r.counts.inv_check_bad), '0 0');
  end
  same ('wide16: seconds for the sample', dec (runs.wide16.seconds, 3), '4.249');
  same ('wide32: seconds for the sample', dec (runs.wide32.seconds, 3), '15.448');
  same ('wide16: share of all pairs sampled, 1 in', num (floor (2^32 / 16777216)), '256');
end

function check_cost ()
  section ('What exhaustive costs');
  mlist = [4, 5, 8, 10, 16, 32];
  st = {'256', '1024', '65536', '1048576', '4294967296', '18446744073709551616'};
  for i = 1:numel (mlist)
    same (sprintf ('m = %d: pairs a, b', mlist(i)), pow2str (2 * mlist(i)), st{i});
  end
  same ('m = 32: pairs, rounded', sprintf ('%.2e', 2^64), '1.84e+19');
  bench = load_json ('gf_bench.json');
  runs = bench.runs;
  s16 = runs.wide16.seconds * 2^32 / runs.wide16.counts.pairs;
  same ('m = 16: every pair at the measured rate, minutes', dec (s16 / 60, 1), '18.1');
  rate32 = runs.wide32.counts.pairs / runs.wide32.seconds;
  years = 2^64 / rate32 / (365.25 * 86400);
  same ('m = 32: pairs per second measured', num (round (rate32)), '1086045');
  same ('m = 32: every pair at the measured rate, years', num (round (years / 1000) * 1000), '538000');
end

function check_formal ()
  section ('A proof instead of a count, from data/ch45/gf_formal.json');
  rec = load_json ('gf_formal.json');
  same ('time limit per task, seconds', dec (rec.limit_seconds, 1), '300');
  stated = {'all_gf16', 'PASS', '0.4'; 'all_gf32', 'PASS', '0.4'; 'all_aes', 'PASS', '46.9'; ...
            'all_raid6', 'PASS', '44'; 'equiv_gf16', 'PASS', '0.6'; 'equiv_aes', 'PASS', '13.3'; ...
            'comm_gf16', 'PASS', '0.4'; 'comm_aes', 'PASS', '12.9'; 'inv_gf16', 'PASS', '0.5'; ...
            'inv_aes', 'PASS', '0.4'; 'sqr_gf16', 'PASS', '0.4'; 'sqr_aes', 'PASS', '0.4'; ...
            'cmul_gf16', 'PASS', '0.4'; 'cmul_aes', 'PASS', '0.4'; 'equiv_wide16', 'TIMEOUT', '300'; ...
            'equiv_wide32', 'TIMEOUT', '300'; 'comm_wide16', 'TIMEOUT', '300'; ...
            'comm_wide32', 'TIMEOUT', '300'; 'inv_wide16', 'PASS', '102.4'; 'inv_wide32', 'TIMEOUT', '300'; ...
            'sqr_wide16', 'PASS', '19.6'; 'sqr_wide32', 'TIMEOUT', '300'; 'cmul_wide16', 'PASS', '0.5'; ...
            'cmul_wide32', 'PASS', '0.9'; 'cover_aes', 'PASS', '0.5'; 'vacuous_prove_aes', 'PASS', '0.4'; ...
            'vacuous_cover_aes', 'FAIL', '0.5'; 'bug_aes', 'FAIL', '0.6'};
  for i = 1:rows (stated)
    t = rec.tasks.(stated{i, 1});
    same (sprintf ('%s: verdict and seconds', stated{i, 1}), sprintf ('%s %s', t.status, dec (t.seconds, 1)), ...
          sprintf ('%s %s', stated{i, 2}, stated{i, 3}));
  end
  unexpected = 0;
  for k = fieldnames (rec.tasks)'
    t = rec.tasks.(k{1});
    if (~any (strcmp (t.status, strsplit (t.expected, '|'))))
      unexpected = unexpected + 1;
    end
  end
  names = fieldnames (rec.tasks);
  same ('tasks run', num (numel (names)), '28');
  st = cellfun (@(k) rec.tasks.(k).status, names, 'UniformOutput', false);
  same ('tasks ending PASS', num (sum (strcmp (st, 'PASS'))), '20');
  same ('tasks ending TIMEOUT', num (sum (strcmp (st, 'TIMEOUT'))), '6');
  same ('tasks ending FAIL', num (sum (strcmp (st, 'FAIL'))), '2');
  apart = 0;
  for c = {'equiv', 'comm', 'inv', 'sqr', 'cmul'}
    apart = apart + rec.tasks.([c{1} '_aes']).seconds;
  end
  same ('aes: the five guarantees proved one at a time, seconds in all', dec (apart, 1), '27.4');
  same ('tasks whose verdict differs from the one expected', num (unexpected), '0');
end


check_fields ();
check_multipliers ();
check_linear ();
check_inverter ();
check_vectors ();
check_faults ();
check_random ();
check_bench ();
check_cost ();
check_formal ();
printf ('\nAll chapter 45 numbers reproduced.\n');
