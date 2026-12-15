% Reproduce every number in chapter 42 of Error Correction Coding,
% "Bases, Composite Fields and Inversion", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch42_bases_composite_fields_and_inversion.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch42_bases_composite_fields_and_inversion.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A field element is a whole number whose bit k is the coefficient
% of x^k: GF(16) is reduced by x^4 + x + 1 and the AES field by
% x^8 + x^4 + x^3 + x + 1. An element of the tower GF((2^4)^2) is a byte whose
% high nibble is the coefficient of Y and whose low nibble is the constant
% term. The exhaustive checks over all 65536 pairs run on whole arrays at
% once, through multiplication tables that are themselves built from the
% shift-and-add product, so nothing here is sampled. Exponents too large for a
% double, such as 2^128 - 2, are followed as vectors of binary digits.

1;


% Helpers ----------------------------------------------------------------------

function v = P4 ()
  v = 19;    % x^4 + x + 1
end

function v = P8 ()
  v = 283;   % x^8 + x^4 + x^3 + x + 1
end

function v = LAMBDA ()
  v = 9;     % alpha^14, the constant in Y^2 + Y + lambda
end

% AND and XOR gates of the Mastrovito multiplier for the field polynomial p,
% chapter 41: m^2 AND gates and (m - 1)(m + w - 2) XOR gates, where m is the
% degree of p and w its number of terms.
function v = mastrovito (p)
  m = deg (p);
  w = weight (p);
  v = [m * m, (m - 1) * (m + w - 2)];
end

function v = MUL16 ()
  v = mastrovito (P4 ());       % the GF(16) multiplier for x^4 + x + 1
end

function v = MUL256 ()
  v = mastrovito (P8 ());       % the GF(256) multiplier for 0x11B
end

function s = num (v)
  s = sprintf ('%d', v);
end

function s = jn (v)
  s = strjoin (arrayfun (@(x) sprintf ('%d', x), v(:)', 'UniformOutput', false), ' ');
end

function s = vec (bits)
  s = ['(' strjoin(arrayfun (@(x) sprintf ('%d', x), bits(:)', 'UniformOutput', false), ', ') ')'];
end

function s = hx (v)
  s = sprintf ('0x%02X', v);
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


% Polynomials over GF(2) as whole numbers --------------------------------------

function d = deg (p)
  if (p == 0)
    d = -1;
  else
    d = numel (dec2bin (p)) - 1;
  end
end

function out = clmul (a, b)
  out = 0;
  while (b > 0)
    if (bitand (b, 1))
      out = bitxor (out, a);
    end
    a = a * 2;
    b = floor (b / 2);
  end
end

function a = polymod (a, p)
  d = deg (p);
  while (a ~= 0 && deg (a) >= d)
    a = bitxor (a, p * 2 ^ (deg (a) - d));
  end
end

function [q, a] = polydivmod (a, b)
  q = 0;
  while (a ~= 0 && deg (a) >= deg (b))
    s = deg (a) - deg (b);
    q = bitxor (q, 2 ^ s);
    a = bitxor (a, b * 2 ^ s);
  end
end

function c = mulmod (a, b, p)
  c = polymod (clmul (a, b), p);
end

function n = weight (v)
  n = sum (dec2bin (v) == '1');
end

function s = word (v, m)
  s = dec2bin (v, m);
end

function s = words (list, m)
  s = strjoin (arrayfun (@(x) dec2bin (x, m), list(:)', 'UniformOutput', false), ' ');
end

function s = poly_text (v)
  if (v == 0)
    s = '0';
    return;
  end
  terms = {};
  for k = deg (v):-1:0
    if (bitand (v, 2 ^ k))
      if (k == 0)
        terms{end + 1} = '1';
      elseif (k == 1)
        terms{end + 1} = 'x';
      else
        terms{end + 1} = sprintf ('x^%d', k);
      end
    end
  end
  s = strjoin (terms, ' + ');
end

% alpha^k, where alpha is the class of x.
function out = apow (k, p)
  out = 1;
  for r = 1:k
    out = mulmod (out, 2, p);
  end
end

function k = log_of (v, p)
  cur = 1;
  for k = 0:2 ^ deg (p) - 2
    if (cur == v)
      return;
    end
    cur = mulmod (cur, 2, p);
  end
  error ('log_of: %d is not a power of alpha', v);
end

function s = name (v, p)
  s = sprintf ('alpha^%d', log_of (v, p));
end

function s = names (list, p)
  s = strjoin (arrayfun (@(x) name (x, p), list(:)', 'UniformOutput', false), ' ');
end

% The inverse by search, with 0 sent to 0 as FIPS 197 does.
function b = inv_search (a, p)
  b = 0;
  if (p == P8 ())
    r = find (m256 (a, 0:255) == 1, 1);
    if (~isempty (r))
      b = r - 1;
    end
    return;
  end
  for c = 1:2 ^ deg (p) - 1
    if (mulmod (a, c, p) == 1)
      b = c;
      return;
    end
  end
end

% Products in GF(16) and in the AES field by table, for whole arrays at once.
% Each table is filled by the shift-and-add product above.
function c = m16 (a, b)
  persistent T
  if (isempty (T))
    T = zeros (16);
    for i = 0:15
      for j = 0:15
        T(i + 1, j + 1) = mulmod (i, j, P4 ());
      end
    end
  end
  c = T(a + 16 * b + 1);
end

function c = m256 (a, b)
  persistent T
  if (isempty (T))
    [A, B] = ndgrid (0:255, 0:255);
    x = zeros (size (A));
    for j = 0:7
      sel = bitand (B, 2 ^ j) > 0;
      x(sel) = bitxor (x(sel), A(sel) * 2 ^ j);
    end
    for k = 14:-1:8
      sel = bitand (x, 2 ^ k) > 0;
      x(sel) = bitxor (x(sel), P8 () * 2 ^ (k - 8));
    end
    T = x;
  end
  c = T(a + 256 * b + 1);
end


% Linear maps over GF(2): row i is a mask over the input bits ------------------

function r = rows_from_cols (cols, m)
  r = zeros (1, m);
  for i = 0:m - 1
    for j = 0:m - 1
      if (bitand (cols(j + 1), 2 ^ i))
        r(i + 1) = r(i + 1) + 2 ^ j;
      end
    end
  end
end

% Works on a scalar or on a whole array of inputs.
function out = apply (rows, v)
  out = zeros (size (v));
  for i = 1:numel (rows)
    x = bitand (rows(i), v);
    par = zeros (size (v));
    while (any (x(:)))
      par = bitxor (par, bitand (x, 1));
      x = floor (x / 2);
    end
    out = out + par * 2 ^ (i - 1);
  end
end

% The rows of the map that applies second, then first.
function r = compose (first, second, m)
  cols = zeros (1, m);
  for j = 0:m - 1
    cols(j + 1) = apply (first, apply (second, 2 ^ j));
  end
  r = rows_from_cols (cols, m);
end

function r = invert_rows (rows, m)
  vals = apply (rows, 0:2 ^ m - 1);
  cols = zeros (1, m);
  for k = 0:m - 1
    cols(k + 1) = find (vals == 2 ^ k, 1) - 1;
  end
  r = rows_from_cols (cols, m);
end

function n = ones_in (rows)
  n = 0;
  for i = 1:numel (rows)
    n = n + weight (rows(i));
  end
end

function r = square_rows (p)
  m = deg (p);
  cols = zeros (1, m);
  for j = 0:m - 1
    cols(j + 1) = polymod (2 ^ (2 * j), p);
  end
  r = rows_from_cols (cols, m);
end

function r = constant_rows (beta, p)
  m = deg (p);
  cols = zeros (1, m);
  for j = 0:m - 1
    cols(j + 1) = mulmod (beta, 2 ^ j, p);
  end
  r = rows_from_cols (cols, m);
end

function n = naive_cost (r)
  n = 0;
  for i = 1:numel (r)
    n = n + max (weight (r(i)) - 1, 0);
  end
end

% Fewest two-input XOR gates that produce every row, by breadth-first search
% over the sets of linear forms computed so far. A set is a whole number whose
% bit f says that form f is available.
function steps = minimum_cost (r, m)
  F = 2 ^ m - 1;
  goal = 0;
  for i = 1:numel (r)
    if (r(i))
      goal = bitor (goal, 2 ^ r(i));
    end
  end
  state = 0;
  for k = 0:m - 1
    state = state + 2 ^ (2 ^ k);
  end
  level = state;
  seen = false (1, 2 ^ (F + 1));
  seen(state + 1) = true;
  steps = 0;
  while (true)
    for s = level
      if (bitand (s, goal) == goal)
        return;
      end
    end
    nxt = zeros (1, 0);
    for s = level
      have = find (bitand (s, 2 .^ (1:F)) > 0);
      for f = 1:F
        if (bitand (s, 2 ^ f))
          continue;
        end
        if (any (bitand (s, 2 .^ bitxor (f, have)) > 0))
          t = s + 2 ^ f;
          if (~seen(t + 1))
            seen(t + 1) = true;
            nxt(end + 1) = t;
          end
        end
      end
    end
    level = nxt;
    steps = steps + 1;
  end
end

% Repeatedly compute the pair of signals that appears together in the most
% rows, and replace the pair by its sum in those rows. Ties go to the pair whose
% first and then second signal was made earliest. R(i, s) says whether signal s
% is still a term of row i, and R' * R counts the rows each pair shares.
function cost = greedy_cost (r, m)
  nr = numel (r);
  ones_total = 0;
  for i = 1:nr
    ones_total = ones_total + weight (r(i));
  end
  R = false (nr, m + ones_total);
  for i = 1:nr
    for k = 0:m - 1
      R(i, k + 1) = bitand (r(i), 2 ^ k) > 0;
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


% Bases ------------------------------------------------------------------------

function out = combo (bits, basis)
  out = 0;
  for i = 1:numel (basis)
    if (bits(i))
      out = bitxor (out, basis(i));
    end
  end
end

function bits = coords (z, basis)
  m = numel (basis);
  for v = 0:2 ^ m - 1
    bits = double (bitand (v, 2 .^ (0:m - 1)) > 0);
    if (combo (bits, basis) == z)
      return;
    end
  end
  error ('coords: %d', z);
end

function v = bits_value (bits)
  v = sum (bits(:)' .* 2 .^ (0:numel (bits) - 1));
end

function ok = is_basis (basis)
  m = numel (basis);
  vals = zeros (1, 2 ^ m);
  for v = 0:2 ^ m - 1
    vals(v + 1) = combo (double (bitand (v, 2 .^ (0:m - 1)) > 0), basis);
  end
  ok = numel (unique (vals)) == 2 ^ m;
end

function out = conjugates (beta, p)
  out = beta;
  for r = 1:deg (p) - 1
    out(end + 1) = mulmod (out(end), out(end), p);
  end
end

function b = normal_basis ()
  b = conjugates (apow (3, P4 ()), P4 ());
end

% Entry (i, j) is the coefficient of the first basis element in basis(i) * basis(j).
function M = normal_matrix (basis, p)
  m = numel (basis);
  M = zeros (m);
  for i = 1:m
    for j = 1:m
      c = coords (mulmod (basis(i), basis(j), p), basis);
      M(i, j) = c(1);
    end
  end
end

function n = matrix_ones (M)
  n = sum (M(:));
end

function s = matrix_text (M)
  parts = cell (1, rows (M));
  for i = 1:rows (M)
    parts{i} = sprintf ('%d', M(i, :));
  end
  s = strjoin (parts, ' ');
end

function s = f_form (a, b, M)
  s = mod (a(:)' * M * b(:), 2);
end

function out = rot (a, k)
  m = numel (a);
  out = zeros (1, m);
  for i = 0:m - 1
    out(i + 1) = a(mod (i + k, m) + 1);
  end
end

function c = massey_omura (a, b, M)
  m = numel (a);
  c = zeros (1, m);
  for k = 0:m - 1
    c(k + 1) = f_form (rot (a, k), rot (b, k), M);
  end
end

% AND and XOR gates of m copies of the factored form, each inner sum built once.
function [ands, xors] = shared_parallel_cost (M)
  m = rows (M);
  inner = zeros (1, 0);
  ands = 0;
  outer = 0;
  for k = 0:m - 1
    r = 0;
    for i = 1:m
      s = 0;
      for j = 0:m - 1
        if (M(i, j + 1))
          s = bitor (s, 2 ^ mod (j + k, m));
        end
      end
      if (s)
        r = r + 1;
        if (weight (s) > 1)
          inner(end + 1) = s;
        end
      end
    end
    ands = ands + r;
    outer = outer + r - 1;
  end
  xors = outer;
  for s = unique (inner)(:)'
    xors = xors + weight (s) - 1;
  end
end

function t = tr (z, p)
  t = 0;
  s = z;
  for r = 1:deg (p)
    t = bitxor (t, s);
    s = mulmod (s, s, p);
  end
end

function out = dual_basis (basis, p)
  m = numel (basis);
  out = zeros (1, 0);
  for j = 1:m
    for z = 1:2 ^ m - 1
      ok = true;
      for i = 1:m
        if (tr (mulmod (basis(i), z, p), p) ~= (i == j))
          ok = false;
          break;
        end
      end
      if (ok)
        out(end + 1) = z;
        break;
      end
    end
  end
end

function z = dual_coords (v, p)
  m = deg (p);
  z = zeros (1, m);
  for j = 0:m - 1
    z(j + 1) = tr (mulmod (v, apow (j, p), p), p);
  end
end

% The trace sequence of a, extended by the recurrence that p gives, and the
% dual-basis coordinates of a * b from it and the polynomial-basis bits of b.
function [seq, c] = berlekamp (a, b, p)
  m = deg (p);
  seq = dual_coords (a, p);
  taps = find (bitand (p, 2 .^ (0:m - 1)) > 0) - 1;
  while (numel (seq) < 2 * m - 1)
    k = numel (seq) - m;
    seq(end + 1) = mod (sum (seq(k + taps + 1)), 2);
  end
  bb = double (bitand (b, 2 .^ (0:m - 1)) > 0);
  c = zeros (1, m);
  for j = 0:m - 1
    c(j + 1) = mod (sum (bb .* seq((0:m - 1) + j + 1)), 2);
  end
end


% Inversion --------------------------------------------------------------------

function [squares, pr] = fermat (a, p)
  squares = zeros (1, 0);
  s = a;
  for r = 1:deg (p) - 1
    s = mulmod (s, s, p);
    squares(end + 1) = s;
  end
  pr = squares(1);
  for i = 2:numel (squares)
    pr = mulmod (pr, squares(i), p);
  end
end

% The indices k of gamma_k = a^(2^k - 1) in the order computed, reading the bits
% of m - 1 from the top, with the multiplications and squarings spent, the
% final squaring included.
function [chain, mults, sqs] = it_plan (m)
  bits = dec2bin (m - 1);
  chain = 1;
  k = 1;
  mults = 0;
  sqs = 0;
  for bit = bits(2:end)
    sqs = sqs + k;
    mults = mults + 1;
    k = k * 2;
    chain(end + 1) = k;
    if (bit == '1')
      sqs = sqs + 1;
      mults = mults + 1;
      k = k + 1;
      chain(end + 1) = k;
    end
  end
  sqs = sqs + 1;
end

function n = it_formula (m)
  v = m - 1;
  n = (numel (dec2bin (v)) - 1) + weight (v) - 1;
end

% Whole numbers as vectors of binary digits, least significant first, for
% exponents past the 53 bits a double holds exactly.
function s = bin_add (a, b)
  n = max (numel (a), numel (b)) + 1;
  a(end + 1:n) = 0;
  b(end + 1:n) = 0;
  s = zeros (1, n);
  c = 0;
  for i = 1:n
    t = a(i) + b(i) + c;
    s(i) = mod (t, 2);
    c = floor (t / 2);
  end
  last = find (s, 1, 'last');
  s = s(1:last);
end

function s = bin_shift (a, k)
  s = [zeros(1, k), a];
end

% Follow the exponent of a that the plan produces and compare it with 2^m - 2.
function ok = it_exponent_ok (m)
  bits = dec2bin (m - 1);
  k = 1;
  e = 1;
  for bit = bits(2:end)
    e = bin_add (bin_shift (e, k), e);
    k = k * 2;
    if (bit == '1')
      e = bin_add (bin_shift (e, 1), 1);
      k = k + 1;
    end
  end
  e = bin_shift (e, 1);
  ok = isequal (e, [0, ones(1, m - 1)]);
end

function [gamma_, inv] = itoh_tsujii (a, p)
  bits = dec2bin (deg (p) - 1);
  gamma_ = zeros (1, deg (p));
  gamma_(1) = a;
  k = 1;
  cur = a;
  for bit = bits(2:end)
    t = cur;
    for r = 1:k
      t = mulmod (t, t, p);
    end
    cur = mulmod (t, cur, p);
    k = k * 2;
    gamma_(k) = cur;
    if (bit == '1')
      cur = mulmod (mulmod (cur, cur, p), a, p);
      k = k + 1;
      gamma_(k) = cur;
    end
  end
  inv = mulmod (cur, cur, p);
end

function [steps, inv] = euclid_inverse (a, p)
  r0 = p;
  r1 = a;
  t0 = 0;
  t1 = 1;
  steps = zeros (0, 3);
  while (r1 ~= 1)
    [q, r] = polydivmod (r0, r1);
    t = bitxor (t0, clmul (q, t1));
    steps(end + 1, :) = [q, r, t];
    r0 = r1;
    r1 = r;
    t0 = t1;
    t1 = t;
  end
  inv = polymod (t1, p);
end

function g = half_g (g, p)
  if (bitand (g, 1))
    g = floor (bitxor (g, p) / 2);
  else
    g = floor (g / 2);
  end
end

% Each clock either halves u or v, or adds the lower-degree one into the other
% and halves the sum. g1 * a = u and g2 * a = v modulo p throughout.
function [inv, clocks, kinds, regs] = binary_euclid (a, p)
  u = a;
  v = p;
  g1 = 1;
  g2 = 0;
  kinds = {};
  regs = zeros (0, 4);
  while (u ~= 1 && v ~= 1)
    if (bitand (u, 1) == 0)
      u = floor (u / 2);
      g1 = half_g (g1, p);
      kind = 'halve u';
    elseif (bitand (v, 1) == 0)
      v = floor (v / 2);
      g2 = half_g (g2, p);
      kind = 'halve v';
    elseif (deg (u) > deg (v))
      u = floor (bitxor (u, v) / 2);
      g1 = half_g (bitxor (g1, g2), p);
      kind = 'u + v, halve';
    else
      v = floor (bitxor (v, u) / 2);
      g2 = half_g (bitxor (g2, g1), p);
      kind = 'v + u, halve';
    end
    kinds{end + 1} = kind;
    regs(end + 1, :) = [u, v, g1, g2];
  end
  if (u == 1)
    inv = g1;
  else
    inv = g2;
  end
  clocks = numel (kinds);
end

% h(c + 1) is the number of nonzero elements that need c clocks.
function h = euclid_histogram (p)
  h = zeros (1, 2 * deg (p));
  for a = 1:2 ^ deg (p) - 1
    [~, c] = binary_euclid (a, p);
    h(c + 1) = h(c + 1) + 1;
  end
end


% The tower GF((2^4)^2) and the AES S-box --------------------------------------

function c = tower_schoolbook (a, b)
  ah = floor (a / 16); al = mod (a, 16); bh = floor (b / 16); bl = mod (b, 16);
  hh = m16 (ah, bh);
  high = bitxor (bitxor (hh, m16 (ah, bl)), m16 (al, bh));
  c = high * 16 + bitxor (m16 (al, bl), m16 (LAMBDA (), hh));
end

function c = tower_mul (a, b)
  ah = floor (a / 16); al = mod (a, 16); bh = floor (b / 16); bl = mod (b, 16);
  hh = m16 (ah, bh);
  ll = m16 (al, bl);
  mid = m16 (bitxor (ah, al), bitxor (bh, bl));
  c = bitxor (mid, ll) * 16 + bitxor (ll, m16 (LAMBDA (), hh));
end

function out = tower_power (a, k)
  out = ones (size (a));
  for r = 1:k
    out = tower_mul (out, a);
  end
end

function d = tower_norm (a)
  ah = floor (a / 16); al = mod (a, 16);
  d = bitxor (bitxor (m16 (LAMBDA (), m16 (ah, ah)), m16 (ah, al)), m16 (al, al));
end

function y = tower_inverse (a)
  ah = floor (a / 16); al = mod (a, 16);
  [~, di] = itoh_tsujii (tower_norm (a), P4 ());
  y = mulmod (ah, di, P4 ()) * 16 + mulmod (bitxor (ah, al), di, P4 ());
end

function r = affine ()
  r = zeros (1, 8);
  for i = 0:7
    for d = [0 4 5 6 7]
      r(i + 1) = r(i + 1) + 2 ^ mod (i + d, 8);
    end
  end
end

function s = sbox_direct (x)
  s = bitxor (apply (affine (), inv_search (x, P8 ())), 99);
end

function t = tower_tables ()
  R = 0:255;
  pw = ones (size (R));
  s = zeros (size (R));
  for k = 0:8
    if (bitand (P8 (), 2 ^ k))
      s = bitxor (s, pw);
    end
    pw = tower_mul (pw, R);
  end
  roots_ = R(s == 0);
  best = Inf;
  for rho = roots_
    cols = zeros (1, 8);
    for i = 0:7
      cols(i + 1) = tower_power (rho, i);
    end
    phi = rows_from_cols (cols, 8);
    merged = compose (affine (), invert_rows (phi, 8), 8);
    total = ones_in (phi) + ones_in (merged);
    if (total < best)
      best = total;
      t.rho = rho;
      t.phi = phi;
      t.merged = merged;
    end
  end
  t.roots = roots_;
  t.total = best;
  t.phi_inv = invert_rows (t.phi, 8);
end

function s = sbox_tower (x, t)
  s = bitxor (apply (t.merged, tower_inverse (apply (t.phi, x))), 99);
end


% Checks -----------------------------------------------------------------------

function check_opening ()
  section ('The opening example: alpha^13 in three bases');
  NB = normal_basis ();
  a = apow (13, P4 ());
  same ('alpha^13 in the polynomial basis (a3 a2 a1 a0)', word (a, 4), '1101');
  same ('alpha^13 in the normal basis (a0, a1, a2, a3)', vec (coords (a, NB)), '(1, 0, 1, 1)');
  same ('alpha^13 in the dual basis (z0, z1, z2, z3)', vec (dual_coords (a, P4 ())), '(1, 1, 0, 0)');
  s = mulmod (a, a, P4 ());
  same ('(alpha^13)^2', name (s, P4 ()), 'alpha^11');
  same ('alpha^11 in the polynomial basis', word (s, 4), '1110');
  same ('alpha^11 in the normal basis', vec (coords (s, NB)), '(1, 1, 0, 1)');
  same ('inverse of alpha^13', name (inv_search (a, P4 ()), P4 ()), 'alpha^2');
end

function check_normal_basis ()
  section ('Normal bases of GF(16)');
  p = P4 ();
  NB = normal_basis ();
  normal = zeros (1, 0);
  for k = 0:14
    if (is_basis (conjugates (apow (k, p), p)))
      normal(end + 1) = k;
    end
  end
  same ('exponents k with alpha^k normal', jn (normal), '3 6 7 9 11 12 13 14');
  same ('number of normal elements', num (numel (normal)), '8');
  same ('conjugates of alpha^3', names (NB, p), 'alpha^3 alpha^6 alpha^12 alpha^9');
  same ('their words', words (NB, 4), '1000 1100 1111 1010');
  same ('conjugates of alpha^5', names (conjugates (apow (5, p), p), p), 'alpha^5 alpha^10 alpha^5 alpha^10');
  same ('conjugates of 1', words (conjugates (1, p), 4), '0001 0001 0001 0001');
  s = 0;
  for c = NB
    s = bitxor (s, c);
  end
  same ('sum of the normal basis', word (s, 4), '0001');
  s1 = 0;
  for c = conjugates (apow (1, p), p)
    s1 = bitxor (s1, c);
  end
  same ('sum of the conjugates of alpha', word (s1, 4), '0000');
  same ('conjugates of alpha^7', names (conjugates (apow (7, p), p), p), 'alpha^7 alpha^14 alpha^13 alpha^11');
  same ('trace of alpha^3', num (tr (apow (3, p), p)), '1');
  same ('(alpha^3)^5', word (apow (15, p), 4), '0001');
  ok = true;
  for z = 0:15
    ok = ok && isequal (coords (mulmod (z, z, p), NB), rot (coords (z, NB), -1));
  end
  require ('squaring rotates normal coordinates for all 16 elements', ok);
  parts = cell (1, 15);
  for k = 0:14
    parts{k + 1} = ['(' sprintf('%d', coords (apow (k, p), NB)) ')'];
  end
  same ('normal coordinates of alpha^0 .. alpha^14', strjoin (parts, ' '), ...
        '(1111) (1001) (1100) (1000) (0110) (0101) (0100) (1110) (0011) (0001) (1010) (1101) (0010) (1011) (0111)');
  same ('words of alpha^0 .. alpha^14', words (arrayfun (@(k) apow (k, p), 0:14), 4), ...
        '0001 0010 0100 1000 0011 0110 1100 1011 0101 1010 0111 1110 1111 1101 1001');
  ks = [0 1 2 3 5 7 13 14];
  st = {'(1, 1, 1, 1)', '(1, 0, 0, 1)', '(1, 1, 0, 0)', '(1, 0, 0, 0)', ...
        '(0, 1, 0, 1)', '(1, 1, 1, 0)', '(1, 0, 1, 1)', '(0, 1, 1, 1)'};
  for i = 1:numel (ks)
    same (sprintf ('normal coordinates of alpha^%d', ks(i)), vec (coords (apow (ks(i), p), NB)), st{i});
  end
  same ('rotation of alpha^5 = (0, 1, 0, 1) gives', name (combo (rot ([0 1 0 1], -1), NB), p), 'alpha^10');

  section ('Changing basis between polynomial and normal coordinates');
  n2p = rows_from_cols (NB, 4);
  cols = zeros (1, 4);
  for j = 0:3
    cols(j + 1) = bits_value (coords (2 ^ j, NB));
  end
  p2n = rows_from_cols (cols, 4);
  same ('normal to polynomial rows p0 .. p3 (masks a3 a2 a1 a0)', words (n2p, 4), '0100 1100 0110 1111');
  same ('normal to polynomial, XOR gates row by row', num (naive_cost (n2p)), '5');
  same ('normal to polynomial, fewest XOR gates', num (minimum_cost (n2p, 4)), '4');
  same ('polynomial to normal rows a0 .. a3 (masks p3 p2 p1 p0)', words (p2n, 4), '1111 0101 0001 0011');
  same ('polynomial to normal, XOR gates row by row', num (naive_cost (p2n)), '5');
  same ('polynomial to normal, fewest XOR gates', num (minimum_cost (p2n, 4)), '4');
  require ('the two maps are inverses', isequal (compose (n2p, p2n, 4), [1 2 4 8]));
  same ('normal (1, 0, 1, 1) through the map', word (apply (n2p, bits_value ([1 0 1 1])), 4), '1101');
end

function check_massey_omura ()
  section ('The multiplication matrix and the Massey-Omura rule');
  p = P4 ();
  NB = normal_basis ();
  m0 = normal_matrix (NB, p);
  pairs = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
  prods = zeros (1, 6);
  for k = 1:6
    prods(k) = mulmod (NB(pairs(k, 1)), NB(pairs(k, 2)), p);
  end
  same ('products beta^(2^i) beta^(2^j), (i, j) = 01 02 03 12 13 23', names (prods, p), ...
        'alpha^9 alpha^0 alpha^12 alpha^3 alpha^0 alpha^6');
  same ('M0, rows i = 0 .. 3', matrix_text (m0), '0010 0011 1100 0101');
  T = zeros (4, 4);
  for i = 1:4
    T(i, :) = coords (mulmod (NB(1), NB(i), p), NB);
  end
  same ('rows of T, beta beta^(2^i) in normal coordinates', ...
        strjoin (arrayfun (@(i) sprintf ('%d', T(i, :)), 1:4, 'UniformOutput', false), ' '), '0100 0001 1111 0010');
  same ('column sums of T', jn (mod (sum (T, 1), 2)), '1 0 0 0');
  same ('ones in T', num (sum (T(:))), '7');
  same ('ones in M0, the complexity C_N', num (matrix_ones (m0)), '7');
  same ('2m - 1 for m = 4', num (2 * 4 - 1), '7');
  require ('M0 is symmetric', isequal (m0, m0'));
  same ('alpha^3 is a fifth root of unity: (alpha^3)^5', num (apow (15, p)), '1');
  same ('exponents 2^i mod 5 for i = 0 .. 3', jn (mod (2 .^ (0:3), 5)), '1 2 4 3');
  same ('beta + beta^2 + beta^3 + beta^4 for beta = alpha^3', ...
        word (bitxor (bitxor (apow (3, p), apow (6, p)), bitxor (apow (9, p), apow (12, p))), 4), '0001');
  other = normal_matrix (conjugates (apow (7, p), p), p);
  same ('C_N of the normal basis from alpha^7', num (matrix_ones (other)), '9');
  cn = zeros (1, 0);
  for k = [3 6 7 9 11 12 13 14]
    cn(end + 1) = matrix_ones (normal_matrix (conjugates (apow (k, p), p), p));
  end
  same ('C_N for the bases from alpha^3, 6, 7, 9, 11, 12, 13, 14', jn (cn), '7 7 9 7 9 7 9 9');

  a = coords (apow (13, p), NB);
  b = coords (apow (7, p), NB);
  sa = {'(1, 0, 1, 1)', '(0, 1, 1, 1)', '(1, 1, 1, 0)', '(1, 1, 0, 1)'};
  sb = {'(1, 1, 1, 0)', '(1, 1, 0, 1)', '(1, 0, 1, 1)', '(0, 1, 1, 1)'};
  sc = [0 1 0 1];
  for k = 0:3
    same (sprintf ('clock %d: rotated a', k), vec (rot (a, k)), sa{k + 1});
    same (sprintf ('clock %d: rotated b', k), vec (rot (b, k)), sb{k + 1});
    same (sprintf ('clock %d: c%d', k, k), num (f_form (rot (a, k), rot (b, k), m0)), num (sc(k + 1)));
  end
  c = massey_omura (a, b, m0);
  same ('alpha^13 * alpha^7 in normal coordinates', vec (c), '(0, 1, 0, 1)');
  same ('which is', name (combo (c, NB), p), 'alpha^5');
  CN = zeros (16, 4);
  for z = 0:15
    CN(z + 1, :) = coords (z, NB);
  end
  ok = true;
  for x = 0:15
    for y = 0:15
      ok = ok && combo (massey_omura (CN(x + 1, :), CN(y + 1, :), m0), NB) == mulmod (x, y, p);
    end
  end
  require ('Massey-Omura agrees with field multiplication for all 256 pairs', ok);
  same ('bit-serial f, direct: AND gates', num (matrix_ones (m0)), '7');
  same ('bit-serial f, direct: XOR gates', num (matrix_ones (m0) - 1), '6');
  rows_nonzero = sum (any (m0, 2));
  inner = sum (max (sum (m0, 2) - 1, 0));
  same ('bit-serial f, factored: AND gates', num (rows_nonzero), '4');
  same ('bit-serial f, factored: XOR gates', num (inner + rows_nonzero - 1), '6');
  same ('parallel, m direct copies: AND gates', num (4 * matrix_ones (m0)), '28');
  same ('parallel, m direct copies: XOR gates', num (4 * (matrix_ones (m0) - 1)), '24');
  [ands, xors] = shared_parallel_cost (m0);
  same ('parallel, factored and shared: AND gates', num (ands), '16');
  same ('parallel, factored and shared: XOR gates', num (xors), '18');
  mul16 = MUL16 ();
  same ('GF(16) Mastrovito multiplier, chapter 41', sprintf ('%d AND %d XOR', mul16(1), mul16(2)), '16 AND 15 XOR');

  section ('Worked example: alpha^2 * alpha^14 by Massey-Omura');
  a = coords (apow (2, p), NB);
  b = coords (apow (14, p), NB);
  same ('alpha^2 normal', vec (a), '(1, 1, 0, 0)');
  same ('alpha^14 normal', vec (b), '(0, 1, 1, 1)');
  cs = [1 0 0 1];
  for k = 0:3
    same (sprintf ('c%d', k), num (f_form (rot (a, k), rot (b, k), m0)), num (cs(k + 1)));
  end
  same ('product', name (combo (massey_omura (a, b, m0), NB), p), 'alpha^1');
end

function check_dual ()
  section ('The trace and the dual of the polynomial basis');
  p = P4 ();
  PB = [1 2 4 8];
  same ('Tr(1), Tr(alpha), Tr(alpha^2), Tr(alpha^3)', vec (arrayfun (@(z) tr (z, p), PB)), '(0, 0, 0, 1)');
  ok = true;
  for z = 0:15
    ok = ok && tr (z, p) == bitand (floor (z / 8), 1);
  end
  require ('Tr(z) equals bit 3 of z for all 16 elements', ok);
  same ('Tr(alpha^7)', num (tr (apow (7, p), p)), '1');
  same ('Tr(alpha^0) .. Tr(alpha^14)', jn (arrayfun (@(k) tr (apow (k, p), p), 0:14)), ...
        '0 0 0 1 0 0 1 1 0 1 0 1 1 1 1');
  dparts = cell (1, 15);
  for k = 0:14
    dparts{k + 1} = ['(' sprintf('%d', dual_coords (apow (k, p), p)) ')'];
  end
  same ('dual coordinates of alpha^0 .. alpha^14', strjoin (dparts, ' '), ...
        '(0001) (0010) (0100) (1001) (0011) (0110) (1101) (1010) (0101) (1011) (0111) (1111) (1110) (1100) (1000)');
  same ('elements of trace 1', num (sum (arrayfun (@(z) tr (z, p), 0:15))), '8');
  dual = dual_basis (PB, p);
  same ('dual basis of 1, alpha, alpha^2, alpha^3', names (dual, p), 'alpha^14 alpha^2 alpha^1 alpha^0');
  same ('dual basis words', words (dual, 4), '1001 0100 0010 0001');
  ks = [13 7 5 2 14 1 9];
  st = {'(1, 1, 0, 0)', '(1, 0, 1, 0)', '(0, 1, 1, 0)', '(0, 1, 0, 0)', '(1, 0, 0, 0)', '(0, 0, 1, 0)', '(1, 0, 1, 1)'};
  for i = 1:numel (ks)
    same (sprintf ('dual coordinates of alpha^%d', ks(i)), vec (dual_coords (apow (ks(i), p), p)), st{i});
  end
  ok = true;
  for z = 0:15
    ok = ok && combo (dual_coords (z, p), dual) == z;
  end
  require ('dual coordinates rebuild every element through the dual basis', ok);
  d2p = rows_from_cols (dual, 4);
  p2d = invert_rows (d2p, 4);
  same ('dual to polynomial rows p0 .. p3 (masks z3 z2 z1 z0)', words (d2p, 4), '1001 0100 0010 0001');
  same ('dual to polynomial XOR gates', num (naive_cost (d2p)), '1');
  same ('polynomial to dual rows z0 .. z3 (masks p3 p2 p1 p0)', words (p2d, 4), '1000 0100 0010 1001');
  same ('polynomial to dual XOR gates', num (naive_cost (p2d)), '1');

  section ('Berlekamp''s dual-basis multiplier');
  [seq, c] = berlekamp (apow (13, p), apow (7, p), p);
  same ('trace sequence a0 .. a6 of alpha^13', vec (seq), '(1, 1, 0, 0, 0, 1, 0)');
  same ('b0 .. b3 of alpha^7', vec (bitand (apow (7, p), 2 .^ (0:3)) > 0), '(1, 1, 0, 1)');
  same ('c0 .. c3 in dual coordinates', vec (c), '(0, 1, 1, 0)');
  same ('which is', name (combo (c, dual), p), 'alpha^5');
  ok = true;
  for x = 0:15
    for y = 0:15
      [~, c] = berlekamp (x, y, p);
      ok = ok && combo (c, dual) == mulmod (x, y, p);
    end
  end
  require ('Berlekamp agrees with field multiplication for all 256 pairs', ok);
  same ('feedback XOR gates, x^4 + x + 1', num (weight (p) - 2), '1');
  same ('bit-serial AND gates', num (deg (p)), '4');
  same ('bit-serial XOR gates', num ((deg (p) - 1) + (weight (p) - 2)), '4');
  [seq, c] = berlekamp (apow (2, p), apow (14, p), p);
  same ('worked example: trace sequence of alpha^2', vec (seq), '(0, 1, 0, 0, 1, 1, 0)');
  same ('worked example: b0 .. b3 of alpha^14', vec (bitand (apow (14, p), 2 .^ (0:3)) > 0), '(1, 0, 0, 1)');
  same ('worked example: c in dual coordinates', vec (c), '(0, 0, 1, 0)');
  same ('worked example: product', name (combo (c, dual), p), 'alpha^1');
end

function check_fermat ()
  section ('Inversion by Fermat''s theorem');
  p = P4 ();
  [squares, pr] = fermat (apow (13, p), p);
  same ('squares of alpha^13', names (squares, p), 'alpha^11 alpha^7 alpha^14');
  same ('their product', name (pr, p), 'alpha^2');
  [squares7, pr7] = fermat (apow (7, p), p);
  same ('squares of alpha^7', names (squares7, p), 'alpha^14 alpha^13 alpha^11');
  same ('product of the squares of alpha^7', name (pr7, p), 'alpha^8');
  same ('2^4 - 2', num (2 ^ 4 - 2), '14');
  same ('13 * 14 mod 15', num (mod (13 * 14, 15)), '2');
  ms = [4 8]; sqs = [3 7]; mus = [2 6];
  for i = 1:2
    same (sprintf ('m = %d: squarings', ms(i)), num (ms(i) - 1), num (sqs(i)));
    same (sprintf ('m = %d: multiplications', ms(i)), num (ms(i) - 2), num (mus(i)));
  end
  ok = true;
  for x = 1:255
    [~, pr] = fermat (x, P8 ());
    ok = ok && mulmod (pr, x, P8 ()) == 1;
  end
  require ('Fermat inverts every nonzero element of the AES field', ok);
end

function check_itoh_tsujii ()
  section ('The Itoh-Tsujii addition chain');
  ms = [4 8 12 16 17 32 64 128];
  its = [2 4 5 6 4 8 10 12];
  fes = [2 6 10 14 15 30 62 126];
  for i = 1:numel (ms)
    m = ms(i);
    [~, mults, sqs] = it_plan (m);
    same (sprintf ('m = %d: Itoh-Tsujii multiplications', m), num (mults), num (its(i)));
    same (sprintf ('m = %d: formula floor(log2(m-1)) + wt(m-1) - 1', m), num (it_formula (m)), num (its(i)));
    same (sprintf ('m = %d: squarings', m), num (sqs), num (m - 1));
    same (sprintf ('m = %d: Fermat multiplications', m), num (m - 2), num (fes(i)));
    require (sprintf ('m = %d: the chain reaches the exponent 2^m - 2', m), it_exponent_ok (m));
  end
  [chain, ~, ~] = it_plan (8);
  same ('chain for m = 8', jn (chain), '1 2 3 6 7');
  [chain, ~, ~] = it_plan (12);
  same ('chain for m = 12', jn (chain), '1 2 4 5 10 11');
  [chain, ~, ~] = it_plan (16);
  same ('chain for m = 16', jn (chain), '1 2 3 6 7 14 15');
  same ('m - 1 = 7 in binary', dec2bin (7), '111');
  same ('m - 1 = 11 in binary', dec2bin (11), '1011');
  [gamma_, inv] = itoh_tsujii (apow (13, P4 ()), P4 ());
  same ('GF(16): gamma_1, gamma_2, gamma_3 for alpha^13', names (gamma_([1 2 3]), P4 ()), 'alpha^13 alpha^9 alpha^1');
  same ('GF(16): inverse', name (inv, P4 ()), 'alpha^2');
  [gamma_, inv] = itoh_tsujii (83, P8 ());
  same ('AES field: gamma_1, gamma_2, gamma_3, gamma_6, gamma_7 for 0x53', ...
        strjoin (arrayfun (@hx, gamma_([1 2 3 6 7]), 'UniformOutput', false), ' '), '0x53 0xC3 0x9E 0x42 0x8C');
  same ('AES field: inverse of 0x53', hx (inv), '0xCA');
  same ('0x53 * 0xCA', hx (mulmod (83, 202, P8 ())), '0x01');
  ok = true;
  for x = 1:15
    [~, inv] = itoh_tsujii (x, P4 ());
    ok = ok && mulmod (inv, x, P4 ()) == 1;
  end
  require ('Itoh-Tsujii inverts every nonzero element of GF(16)', ok);
  ok = true;
  for x = 1:255
    [~, inv] = itoh_tsujii (x, P8 ());
    ok = ok && mulmod (inv, x, P8 ()) == 1;
  end
  require ('Itoh-Tsujii inverts every nonzero element of the AES field', ok);
  mul256 = MUL256 ();
  same ('GF(256) inverter: AND gates', num (4 * mul256(1)), '256');
  sq256 = greedy_cost (square_rows (P8 ()), 8);
  same ('AES-field squarer XOR gates after sharing, chapter 41', num (sq256), '10');
  same ('GF(256) inverter: XOR gates', num (4 * mul256(2) + 7 * sq256), '378');
end

function check_euclid ()
  section ('The extended Euclidean algorithm');
  p = P4 ();
  [steps, inv] = euclid_inverse (apow (13, p), p);
  same ('number of division steps', num (rows (steps)), '2');
  same ('q1', poly_text (steps(1, 1)), 'x + 1');
  same ('r2', poly_text (steps(1, 2)), 'x^2');
  same ('t2', poly_text (steps(1, 3)), 'x + 1');
  same ('q2', poly_text (steps(2, 1)), 'x + 1');
  same ('r3', poly_text (steps(2, 2)), '1');
  same ('t3', poly_text (steps(2, 3)), 'x^2');
  same ('(x + 1)(x^3 + x^2 + 1)', poly_text (clmul (3, 13)), 'x^4 + x^2 + x + 1');
  same ('(x + 1)^2', poly_text (clmul (3, 3)), 'x^2 + 1');
  same ('inverse', name (inv, p), 'alpha^2');

  section ('The binary extended Euclidean algorithm');
  [inv, clocks, kinds, regs] = binary_euclid (apow (13, p), p);
  same ('alpha^13: clocks', num (clocks), '2');
  same ('alpha^13: clock 1 (u, v, g1, g2)', words (regs(1, :), 5), '01101 01111 00001 01001');
  same ('alpha^13: clock 2 (u, v, g1, g2)', words (regs(2, :), 5), '01101 00001 00001 00100');
  same ('alpha^13: inverse', name (inv, p), 'alpha^2');
  worst = zeros (1, 0);
  for k = 0:14
    [~, c] = binary_euclid (apow (k, p), p);
    if (c == 6)
      worst(end + 1) = k;
    end
  end
  same ('GF(16) elements needing 6 clocks', ...
        strjoin (arrayfun (@(k) sprintf ('alpha^%d', k), worst, 'UniformOutput', false), ' '), 'alpha^6 alpha^7');
  [inv, clocks, kinds, regs] = binary_euclid (apow (7, p), p);
  same ('alpha^7: clocks', num (clocks), '6');
  st = {'v + u, halve 01011 01100 00001 01001', 'halve v 01011 00110 00001 01101', ...
        'halve v 01011 00011 00001 01111', 'u + v, halve 00100 00011 00111 01111', ...
        'halve u 00010 00011 01010 01111', 'halve u 00001 00011 00101 01111'};
  for k = 1:clocks
    same (sprintf ('alpha^7: clock %d', k), [kinds{k} ' ' words(regs(k, :), 5)], st{k});
  end
  same ('alpha^7: inverse', name (inv, p), 'alpha^8');
  ok = true;
  for x = 1:15
    ok = ok && mulmod (binary_euclid (x, p), x, p) == 1;
  end
  require ('binary Euclid inverts every nonzero element of GF(16)', ok);
  ok = true;
  for x = 1:255
    ok = ok && mulmod (binary_euclid (x, P8 ()), x, P8 ()) == 1;
  end
  require ('binary Euclid inverts every nonzero element of the AES field', ok);
  h16 = euclid_histogram (p);
  h256 = euclid_histogram (P8 ());
  same ('GF(16): clock counts 0 .. 6', jn (h16(1:7)), '1 1 2 4 3 2 2');
  same ('GF(16): most clocks', num (find (h16, 1, 'last') - 1), '6');
  same ('GF(16): bound 2m - 2', num (2 * 4 - 2), '6');
  same ('AES field: most clocks', num (find (h256, 1, 'last') - 1), '14');
  same ('AES field: bound 2m - 2', num (2 * 8 - 2), '14');
  same ('AES field: elements needing 14 clocks', num (h256(15)), '11');
  same ('AES field: clock counts 0 .. 14', jn (h256(1:15)), '1 1 2 2 4 9 12 15 24 33 42 41 35 23 11');
  total = sum ((0:numel (h256) - 1) .* h256);
  same ('AES field: total clocks over all 255 elements', num (total), '2482');
  same ('AES field: mean clocks, hundredths', num (floor ((200 * total + 255) / (2 * 255))), '973');
end

function check_tower ()
  section ('The tower GF((2^4)^2)');
  p = P4 ();
  lams = zeros (1, 0);
  for k = 0:14
    if (tr (apow (k, p), p) == 1)
      lams(end + 1) = k;
    end
  end
  same ('exponents k with Tr(alpha^k) = 1', jn (lams), '3 6 7 9 11 12 13 14');
  same ('Tr(alpha^14)', num (tr (LAMBDA (), p)), '1');
  same ('lambda', name (LAMBDA (), p), 'alpha^14');
  r = 0:15;
  vals = bitxor (m16 (r, r), r);
  require ('Y^2 + Y + lambda has no root in GF(16)', all (bitxor (vals, LAMBDA ()) ~= 0));
  image = unique (vals);
  same ('size of the image of r -> r^2 + r', num (numel (image)), '8');
  zero_trace = r(arrayfun (@(z) tr (z, p), r) == 0);
  require ('that image is exactly the elements of trace 0', isequal (image(:)', zero_trace));
  lam_rows = constant_rows (LAMBDA (), p);
  same ('multiply by lambda, rows c0 .. c3 (masks b3 b2 b1 b0)', words (lam_rows, 4), '0011 0100 1000 0001');
  same ('multiply by lambda XOR gates', num (naive_cost (lam_rows)), '1');
  a5 = apow (5, p);
  same ('(alpha^5)^2 + alpha^5', word (bitxor (mulmod (a5, a5, p), a5), 4), '0001');
  same ('norm of 0x10', name (tower_norm (16), p), 'alpha^14');
  same ('inverse of 0x10 in the tower', hx (tower_inverse (16)), '0x22');
  same ('cheapest lambda of trace 1 by XOR gates', ...
        num (min (arrayfun (@(k) naive_cost (constant_rows (apow (k, p), p)), lams))), '1');
  sq_rows = square_rows (p);
  same ('GF(16) squarer XOR gates', num (naive_cost (sq_rows)), '2');
  lam_sq = compose (lam_rows, sq_rows, 4);
  same ('lambda times square, rows', words (lam_sq, 4), '0001 1010 1000 0101');
  same ('lambda times square, XOR gates', num (minimum_cost (lam_sq, 4)), '2');
  [A, B] = ndgrid (0:255, 0:255);
  require ('Karatsuba form equals the schoolbook product for all 65536 pairs', ...
           isequal (tower_mul (A, B), tower_schoolbook (A, B)));
  ok = true;
  for x = 1:255
    ok = ok && tower_mul (x, tower_inverse (x)) == 1;
  end
  require ('every nonzero tower element has an inverse by the norm formula', ok);
  require ('the norm lies in GF(16) and is nonzero for every nonzero element', all (tower_norm (1:255) ~= 0));
  mul16 = MUL16 ();
  mul256 = MUL256 ();
  same ('tower multiplier AND gates', num (3 * mul16(1)), '48');
  same ('tower multiplier XOR gates', num (3 * mul16(2) + 4 + 4 + 4 + 4 + naive_cost (lam_rows)), '62');
  same ('GF(256) Mastrovito multiplier, chapter 41', sprintf ('%d AND %d XOR', mul256(1), mul256(2)), '64 AND 77 XOR');
  same ('GF(16) Itoh-Tsujii inverter', ...
        sprintf ('%d AND %d XOR', 2 * mul16(1), 2 * mul16(2) + 3 * naive_cost (sq_rows)), '32 AND 36 XOR');
  [H, L] = ndgrid (0:15, 0:15);
  lam_h2 = m16 (LAMBDA () * ones (size (H)), m16 (H, H));
  require ('lambda a_h^2 + a_h a_l + a_l^2 = lambda a_h^2 + (a_h + a_l) a_l for all 256 pairs', ...
           isequal (bitxor (bitxor (lam_h2, m16 (H, L)), m16 (L, L)), bitxor (lam_h2, m16 (bitxor (H, L), L))));
  as_written = 5 * mul16(2) + minimum_cost (lam_sq, 4) + naive_cost (sq_rows) + 8 + 3 * naive_cost (sq_rows) + 4;
  factored = 5 * mul16(2) + minimum_cost (lam_sq, 4) + 4 + 4 + 3 * naive_cost (sq_rows);
  same ('tower inverter AND gates', num (5 * mul16(1)), '80');
  same ('tower inverter XOR gates, norm as written', num (as_written), '97');
  same ('tower inverter XOR gates, norm factored', num (factored), '91');
end

function check_sbox ()
  section ('The AES S-box through the tower');
  p = P4 ();
  A8 = affine ();
  t = tower_tables ();
  same ('roots of x^8 + x^4 + x^3 + x + 1 in the tower', ...
        strjoin (arrayfun (@hx, t.roots, 'UniformOutput', false), ' '), '0x2C 0x2E 0x35 0x36 0x49 0x4D 0x59 0x5C');
  same ('root with fewest ones in its two matrices', hx (t.rho), '0x2E');
  same ('ones in phi and A phi^-1 together, fewest over the roots', num (t.total), '59');
  same ('rho = (alpha) Y + (alpha^11)', [name(floor (t.rho / 16), p) ' ' name(mod (t.rho, 16), p)], 'alpha^1 alpha^11');
  same ('powers rho^0 .. rho^7', ...
        strjoin (arrayfun (@(i) hx (tower_power (t.rho, i)), 0:7, 'UniformOutput', false), ' '), ...
        '0x01 0x2E 0x49 0x43 0x35 0xD0 0x3D 0xE9');
  same ('ones in phi', num (ones_in (t.phi)), '28');
  same ('phi XOR gates row by row', num (naive_cost (t.phi)), '20');
  same ('phi XOR gates after sharing', num (greedy_cost (t.phi, 8)), '13');
  same ('ones in the merged matrix A phi^-1', num (ones_in (t.merged)), '31');
  same ('merged XOR gates row by row', num (naive_cost (t.merged)), '23');
  same ('merged XOR gates after sharing', num (greedy_cost (t.merged, 8)), '15');
  same ('affine matrix A XOR gates row by row', num (naive_cost (A8)), '32');
  same ('affine matrix A XOR gates after sharing', num (greedy_cost (A8, 8)), '16');
  same ('A row 0 (masks b7 .. b0)', word (A8(1), 8), '11110001');
  x = apply (t.phi, 83);
  same ('phi(0x53)', hx (x), '0x27');
  ah = floor (x / 16);
  al = mod (x, 16);
  same ('a_h, a_l', [name(ah, p) ' ' name(al, p)], 'alpha^1 alpha^10');
  same ('lambda a_h^2', name (mulmod (LAMBDA (), mulmod (ah, ah, p), p), p), 'alpha^1');
  same ('a_h a_l', name (mulmod (ah, al, p), p), 'alpha^11');
  same ('a_l^2', name (mulmod (al, al, p), p), 'alpha^5');
  d = tower_norm (x);
  same ('norm Delta', name (d, p), 'alpha^9');
  same ('norm Delta as a word', word (d, 4), '1010');
  [~, di] = itoh_tsujii (d, p);
  same ('Delta^-1', name (di, p), 'alpha^6');
  same ('a_h + a_l', name (bitxor (ah, al), p), 'alpha^8');
  same ('(a_h + a_l) a_l', name (mulmod (bitxor (ah, al), al, p), p), 'alpha^3');
  y = tower_inverse (x);
  same ('a_h Delta^-1, (a_h + a_l) Delta^-1', [name(floor (y / 16), p) ' ' name(mod (y, 16), p)], 'alpha^7 alpha^14');
  same ('inverse in the tower', hx (y), '0xB9');
  same ('0x27 * 0xB9 in the tower', hx (tower_mul (x, y)), '0x01');
  bh = floor (y / 16);
  bl = mod (y, 16);
  same ('product check: b_h + b_l', name (bitxor (bh, bl), p), 'alpha^1');
  same ('product check: a_h b_h, a_l b_l, (a_h + a_l)(b_h + b_l)', ...
        names ([mulmod(ah, bh, p) mulmod(al, bl, p) mulmod(bitxor (ah, al), bitxor (bh, bl), p)], p), ...
        'alpha^8 alpha^9 alpha^9');
  same ('product check: lambda a_h b_h', name (mulmod (LAMBDA (), mulmod (ah, bh, p), p), p), 'alpha^7');
  same ('phi^-1 of the tower inverse', hx (apply (t.phi_inv, y)), '0xCA');
  same ('A applied to 0xCA', hx (apply (A8, 202)), '0x8E');
  same ('merged matrix applied to 0xB9', hx (apply (t.merged, y)), '0x8E');
  same ('S(0x53) through the tower', hx (sbox_tower (83, t)), '0xED');
  same ('S(0x53) directly', hx (sbox_direct (83)), '0xED');
  same ('S(0x00)', hx (sbox_tower (0, t)), '0x63');
  same ('S(0x01)', hx (sbox_tower (1, t)), '0x7C');
  same ('ones in 0x63, the NOT gates', num (weight (99)), '4');
  ok = true;
  for v = 0:255
    ok = ok && sbox_tower (v, t) == sbox_direct (v);
  end
  require ('tower S-box equals the FIPS 197 definition for all 256 inputs', ok);
  [A, B] = ndgrid (0:255, 0:255);
  lhs = apply (t.phi, m256 (A, B));
  rhs = tower_mul (apply (t.phi, A), apply (t.phi, B));
  require ('phi is a field isomorphism on all 65536 pairs', isequal (lhs, rhs));
  mul16 = MUL16 ();
  mul256 = MUL256 ();
  tower_and = 5 * mul16(1);
  tower_xor = 91 + greedy_cost (t.phi, 8) + greedy_cost (t.merged, 8);
  same ('tower S-box AND gates', num (tower_and), '80');
  same ('tower S-box XOR gates', num (tower_xor), '119');
  same ('direct S-box AND gates', num (4 * mul256(1)), '256');
  same ('direct S-box XOR gates', num (378 + greedy_cost (A8, 8)), '394');
end


check_opening ();
check_normal_basis ();
check_massey_omura ();
check_dual ();
check_fermat ();
check_itoh_tsujii ();
check_euclid ();
check_tower ();
check_sbox ();
printf ('\nAll chapter 42 numbers reproduced.\n');
