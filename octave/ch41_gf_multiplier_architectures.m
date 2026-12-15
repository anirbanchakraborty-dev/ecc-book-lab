% Reproduce every number in chapter 41 of Error Correction Coding,
% "GF Multiplier Architectures", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch41_gf_multiplier_architectures.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch41_gf_multiplier_architectures.py and prints the same lines, which
% tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary polynomial is a whole number whose bit k is the
% coefficient of x^k, handled with bitand, bitxor and multiplication by powers
% of two. A circuit is a netlist of two-input AND and XOR gates held in global
% arrays: for each gate, its kind, its two inputs, the (XOR, AND) count on its
% latest path, which orders a sum so that the two earliest arrivals are joined
% first, and the list of (AND, XOR) path counts that can still be critical.
% A netlist is run on every operand pair at once by giving each input a
% logical column with one row per pair. The fewest XOR gates for a constant
% multiplier come from a breadth-first search over sets of linear forms, and
% the greedy pass works on a logical matrix whose column products count how
% often two signals share a row.

1;


% Helpers ----------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', v);
end

function s = jn (v)
  s = strjoin (arrayfun (@(x) sprintf ('%d', x), v(:)', 'UniformOutput', false), ' ');
end

function s = tup (a, b)
  s = sprintf ('(%d, %d)', a, b);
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

function n = bitlen (x)
  n = deg (x) + 1;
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

function c = mulmod (a, b, p)
  c = polymod (clmul (a, b), p);
end

function n = weight (v)
  n = sum (dec2bin (v) == '1');
end

function s = word (v, m)
  s = dec2bin (v, m);
end

function ok = irreducible (p)
  d = deg (p);
  h = floor (d / 2);
  ok = true;
  for q = 2:(2 ^ (h + 1) - 1)
    if (deg (q) <= h && polymod (p, q) == 0)
      ok = false;
      return;
    end
  end
end

function v = apow (k, p)
  v = 1;
  for i = 1:k
    v = mulmod (v, 2, p);
  end
end

function s = form (mask, letter)
  parts = {};
  for k = 0:bitlen (mask) - 1
    if (bitand (mask, 2 ^ k))
      parts{end + 1} = sprintf ('%s%d', letter, k);
    end
  end
  if (isempty (parts))
    s = '0';
  else
    s = strjoin (parts, '+');
  end
end

function v = value_of (bits)
  v = 0;
  for k = 1:numel (bits)
    v = v + double (bits(k)) * 2 ^ (k - 1);
  end
end


% Netlists of two-input gates --------------------------------------------------
% Kinds: 0 is an input, 1 an AND gate, 2 an XOR gate. KEY(n, :) is the pair
% (XOR gates, AND gates) on the latest path into node n, and PATHS{n} holds the
% rows (AND gates, XOR gates) of the paths into n that no other path matches or
% exceeds in both.

function net_new ()
  global NK NA NB KEY PATHS NAMES
  NK = zeros (1, 0);
  NA = zeros (1, 0);
  NB = zeros (1, 0);
  KEY = zeros (0, 2);
  PATHS = {};
  NAMES = {};
end

function S = net_get ()
  global NK NA NB KEY PATHS NAMES
  S = struct ('NK', NK, 'NA', NA, 'NB', NB);
  S.KEY = KEY;
  S.PATHS = PATHS;
  S.NAMES = NAMES;
end

function id = inp (name)
  global NK NA NB KEY PATHS NAMES
  NK(end + 1) = 0;
  NA(end + 1) = 0;
  NB(end + 1) = 0;
  KEY(end + 1, :) = [0 0];
  PATHS{end + 1} = [0 0];
  NAMES{end + 1} = name;
  id = numel (NK);
end

function ids = inputs (letter, m)
  ids = zeros (1, m);
  for k = 0:m - 1
    ids(k + 1) = inp (sprintf ('%s%d', letter, k));
  end
end

function P = pareto_front (P)
  P = unique (P, 'rows');
  keep = true (size (P, 1), 1);
  for i = 1:size (P, 1)
    for j = 1:size (P, 1)
      if (j ~= i && P(j, 1) >= P(i, 1) && P(j, 2) >= P(i, 2))
        keep(i) = false;
        break;
      end
    end
  end
  P = P(keep, :);
end

function id = gate (kind, i, j)
  global NK NA NB KEY PATHS NAMES
  if (i == j)
    error ('a gate with both inputs on one node');
  end
  k1 = KEY(i, :);
  k2 = KEY(j, :);
  if (k1(1) > k2(1) || (k1(1) == k2(1) && k1(2) >= k2(2)))
    top = k1;
  else
    top = k2;
  end
  both = [PATHS{i}; PATHS{j}];
  if (kind == 2)
    key = [top(1) + 1, top(2)];
    paths = pareto_front ([both(:, 1), both(:, 2) + 1]);
  else
    key = [top(1), top(2) + 1];
    paths = pareto_front ([both(:, 1) + 1, both(:, 2)]);
  end
  NK(end + 1) = kind;
  NA(end + 1) = i;
  NB(end + 1) = j;
  KEY(end + 1, :) = key;
  PATHS{end + 1} = paths;
  NAMES{end + 1} = '';
  id = numel (NK);
end

function id = AND2 (i, j)
  id = gate (1, i, j);
end

function id = XOR2 (i, j)
  id = gate (2, i, j);
end

% The sum of the nodes in ids, joining the two earliest arrivals first. A zero
% id stands for a missing term, and an empty sum returns zero.
function id = total (ids)
  global KEY
  ids = ids(ids ~= 0);
  if (isempty (ids))
    id = 0;
    return;
  end
  items = [KEY(ids, :), (0:numel (ids) - 1)', ids(:)];
  seq = numel (ids);
  while (size (items, 1) > 1)
    items = sortrows (items, [1 2 3]);
    g = XOR2 (items(1, 4), items(2, 4));
    items = [items(3:end, :); KEY(g, :), seq, g];
    seq = seq + 1;
  end
  id = items(1, 4);
end

function [na, nx] = count_gates (S, outs)
  seen = false (1, numel (S.NK));
  stack = outs(outs ~= 0);
  while (~isempty (stack))
    n = stack(end);
    stack(end) = [];
    if (seen(n))
      continue;
    end
    seen(n) = true;
    if (S.NK(n) ~= 0)
      stack = [stack, S.NA(n), S.NB(n)];
    end
  end
  na = sum (S.NK(seen) == 1);
  nx = sum (S.NK(seen) == 2);
end

function s = delay_text (P)
  P = sortrows (P, [-1 -2]);
  terms = cell (1, size (P, 1));
  for i = 1:size (P, 1)
    n = P(i, 1);
    x = P(i, 2);
    parts = {};
    if (n == 1)
      parts{end + 1} = 'TA';
    elseif (n > 1)
      parts{end + 1} = sprintf ('%dTA', n);
    end
    if (x == 1)
      parts{end + 1} = 'TX';
    elseif (x > 1)
      parts{end + 1} = sprintf ('%dTX', x);
    end
    if (isempty (parts))
      terms{i} = '0';
    else
      terms{i} = strjoin (parts, '+');
    end
  end
  if (numel (terms) == 1)
    s = terms{1};
  else
    s = ['max(', strjoin(terms, ','), ')'];
  end
end

function s = delay_of (S, outs)
  P = zeros (0, 2);
  for n = outs(outs ~= 0)
    P = [P; S.PATHS{n}];
  end
  s = delay_text (pareto_front (P));
end

% Run a netlist on L lanes at once. values has one field per input name, each a
% logical column of L rows. Column n of V is the value of node n.
function V = net_eval (S, values, L)
  N = numel (S.NK);
  V = false (L, N);
  for n = 1:N
    switch (S.NK(n))
      case 0
        V(:, n) = values.(S.NAMES{n});
      case 1
        V(:, n) = V(:, S.NA(n)) & V(:, S.NB(n));
      otherwise
        V(:, n) = xor (V(:, S.NA(n)), V(:, S.NB(n)));
    end
  end
end


% Circuits ---------------------------------------------------------------------

% One step of the Galois register: c times x, reduced by p.
function out = tick (c, p)
  m = deg (p);
  top = c(m);
  out = zeros (1, m);
  out(1) = top;
  for k = 1:m - 1
    if (bitand (p, 2 ^ k))
      out(k + 1) = XOR2 (c(k), top);
    else
      out(k + 1) = c(k);
    end
  end
end

function d = schoolbook (a, b)
  la = numel (a);
  lb = numel (b);
  d = zeros (1, la + lb - 1);
  for k = 0:la + lb - 2
    t = zeros (1, 0);
    for i = 0:la - 1
      if (k - i >= 0 && k - i < lb)
        t(end + 1) = AND2 (a(i + 1), b(k - i + 1));
      end
    end
    d(k + 1) = total (t);
  end
end

function c = reduction (d, p)
  m = deg (p);
  terms = cell (1, m);
  for pos = 1:m
    terms{pos} = zeros (1, 0);
  end
  for k = 0:numel (d) - 1
    fold = polymod (2 ^ k, p);
    for pos = 0:m - 1
      if (bitand (fold, 2 ^ pos))
        terms{pos + 1}(end + 1) = d(k + 1);
      end
    end
  end
  c = zeros (1, m);
  for pos = 1:m
    c(pos) = total (terms{pos});
  end
end

function [outs, cols] = mastrovito (a, b, p)
  m = deg (p);
  cols = {a};
  for j = 2:m
    cols{j} = tick (cols{j - 1}, p);
  end
  outs = zeros (1, m);
  for i = 1:m
    t = zeros (1, numel (b));
    for j = 1:numel (b)
      t(j) = AND2 (cols{j}(i), b(j));
    end
    outs(i) = total (t);
  end
end

% Split a and b into low and high halves of n bits, multiply the lows, the
% highs and the sums of the halves, and put the three products back together.
% With share, the sum of the high half of the low product and the low half of
% the high product, needed at two places, is made once.
function out = karatsuba (a, b, cutoff, share)
  L = numel (a);
  if (L <= cutoff)
    out = schoolbook (a, b);
    return;
  end
  n = floor (L / 2);
  p0 = karatsuba (a(1:n), b(1:n), cutoff, share);
  p2 = karatsuba (a(n + 1:end), b(n + 1:end), cutoff, share);
  sa = zeros (1, n);
  for i = 1:n
    sa(i) = XOR2 (a(i), a(n + i));
  end
  sb = zeros (1, n);
  for i = 1:n
    sb(i) = XOR2 (b(i), b(n + i));
  end
  p1 = karatsuba (sa, sb, cutoff, share);
  terms = cell (1, 2 * L - 1);
  for i = 1:2 * L - 1
    terms{i} = zeros (1, 0);
  end
  for k = 0:numel (p0) - 1
    terms{k + 1}(end + 1) = p0(k + 1);
  end
  for k = 0:numel (p2) - 1
    terms{2 * n + k + 1}(end + 1) = p2(k + 1);
  end
  for k = 0:2 * n - 2
    terms{n + k + 1}(end + 1) = p1(k + 1);
  end
  for k = 0:2 * n - 2
    if (share && k <= n - 2)
      pr = XOR2 (p0(n + k + 1), p2(k + 1));
      t = terms{n + k + 1};
      terms{n + k + 1} = [t(t ~= p0(n + k + 1)), p0(k + 1), pr];
      t = terms{2 * n + k + 1};
      terms{2 * n + k + 1} = [t(t ~= p2(k + 1)), p2(n + k + 1), pr];
    elseif (~(share && n <= k))
      terms{n + k + 1} = [terms{n + k + 1}, p0(k + 1), p2(k + 1)];
    end
  end
  out = zeros (1, 2 * L - 1);
  for i = 1:2 * L - 1
    out(i) = total (terms{i});
  end
end


% Operands on every lane: lane t holds the pair a = floor(t / 2^m), b = t mod 2^m

function x = clmul_vec (a, b, m)
  x = zeros (size (a));
  for j = 0:m - 1
    sel = bitand (b, 2 ^ j) > 0;
    x(sel) = bitxor (x(sel), a(sel) * 2 ^ j);
  end
end

function x = polymod_vec (x, p, top)
  d = deg (p);
  for k = top:-1:d
    sel = bitand (x, 2 ^ k) > 0;
    x(sel) = bitxor (x(sel), p * 2 ^ (k - d));
  end
end

function [a_bits, b_bits, prod, poly] = patterns (m, p)
  persistent cache
  if (isempty (cache))
    cache = struct ();
  end
  key = sprintf ('k%d_%d', m, p);
  if (~isfield (cache, key))
    t = (0:2 ^ (2 * m) - 1)';
    a = floor (t / 2 ^ m);
    b = mod (t, 2 ^ m);
    d = clmul_vec (a, b, m);
    c = polymod_vec (d, p, 2 * m - 2);
    e.a = cell (1, m);
    e.b = cell (1, m);
    e.prod = cell (1, m);
    e.poly = cell (1, 2 * m - 1);
    for k = 0:m - 1
      e.a{k + 1} = bitand (a, 2 ^ k) > 0;
      e.b{k + 1} = bitand (b, 2 ^ k) > 0;
      e.prod{k + 1} = bitand (c, 2 ^ k) > 0;
    end
    for k = 0:2 * m - 2
      e.poly{k + 1} = bitand (d, 2 ^ k) > 0;
    end
    cache.(key) = e;
  end
  e = cache.(key);
  a_bits = e.a;
  b_bits = e.b;
  prod = e.prod;
  poly = e.poly;
end

function ok = outputs_correct (S, outs, m, p, unreduced)
  if (nargin < 5)
    unreduced = false;
  end
  [a_bits, b_bits, prod, poly] = patterns (m, p);
  L = 2 ^ (2 * m);
  values = struct ();
  for k = 0:m - 1
    values.(sprintf ('a%d', k)) = a_bits{k + 1};
    values.(sprintf ('b%d', k)) = b_bits{k + 1};
  end
  V = net_eval (S, values, L);
  if (unreduced)
    want = poly;
  else
    want = prod;
  end
  ok = true;
  for k = 1:numel (outs)
    if (outs(k) == 0)
      got = false (L, 1);
    else
      got = V(:, outs(k));
    end
    ok = ok && isequal (got, want{k});
  end
end


% Sequential designs, as the logic of one clock cycle -------------------------

% c <- c x mod p + bit a. The first row of the array has c = 0 and keeps only
% the AND gates.
function [S, out] = msb_cell (p, first)
  if (nargin < 2)
    first = false;
  end
  m = deg (p);
  net_new ();
  c = inputs ('c', m);
  a = inputs ('a', m);
  bit = inp ('bit');
  out = zeros (1, m);
  if (first)
    for k = 1:m
      out(k) = AND2 (bit, a(k));
    end
  else
    s = tick (c, p);
    for k = 1:m
      g = AND2 (bit, a(k));
      out(k) = XOR2 (s(k), g);
    end
  end
  S = net_get ();
end

% c <- c + bit A and A <- A x mod p, with the new c first and the new A after.
function [S, out] = lsb_cell (p)
  m = deg (p);
  net_new ();
  c = inputs ('c', m);
  A = inputs ('A', m);
  bit = inp ('bit');
  out = zeros (1, m);
  for k = 1:m
    g = AND2 (bit, A(k));
    out(k) = XOR2 (c(k), g);
  end
  out = [out, tick(A, p)];
  S = net_get ();
end

% c <- c x^d mod p + (sum over t of bit_t a x^t) mod p.
function [S, out] = digit_cell (p, d)
  m = deg (p);
  net_new ();
  c = inputs ('c', m);
  a = inputs ('a', m);
  bits = zeros (1, d);
  for t = 0:d - 1
    bits(t + 1) = inp (sprintf ('bit%d', t));
  end
  s = c;
  for i = 1:d
    s = tick (s, p);
  end
  ax = {a};
  for i = 2:d
    ax{i} = tick (ax{i - 1}, p);
  end
  out = zeros (1, m);
  for k = 1:m
    t = s(k);
    for j = 1:d
      t(end + 1) = AND2 (bits(j), ax{j}(k));
    end
    out(k) = total (t);
  end
  S = net_get ();
end

function v = lanes_struct (letter, bits)
  v = struct ();
  for k = 1:numel (bits)
    v.(sprintf ('%s%d', letter, k - 1)) = bits{k};
  end
end

function v = merge (v, w)
  f = fieldnames (w);
  for i = 1:numel (f)
    v.(f{i}) = w.(f{i});
  end
end

function trace = run_msb (p, a, b_bits, m, L)
  [S, out] = msb_cell (p);
  c = repmat ({false(L, 1)}, 1, m);
  trace = {};
  for i = m - 1:-1:0
    values = merge (lanes_struct ('c', c), lanes_struct ('a', a));
    values.bit = b_bits{i + 1};
    V = net_eval (S, values, L);
    for k = 1:m
      c{k} = V(:, out(k));
    end
    trace{end + 1} = c;
  end
end

function trace = run_lsb (p, a, b_bits, m, L)
  [S, out] = lsb_cell (p);
  c = repmat ({false(L, 1)}, 1, m);
  big_a = a;
  trace = {};
  for i = 0:m - 1
    values = merge (lanes_struct ('c', c), lanes_struct ('A', big_a));
    values.bit = b_bits{i + 1};
    V = net_eval (S, values, L);
    for k = 1:m
      c{k} = V(:, out(k));
      big_a{k} = V(:, out(m + k));
    end
    trace{end + 1} = {c, big_a};
  end
end

function c = run_digit (p, d, a, b_bits, m, L)
  [S, out] = digit_cell (p, d);
  c = repmat ({false(L, 1)}, 1, m);
  for r = m / d - 1:-1:0
    values = merge (lanes_struct ('c', c), lanes_struct ('a', a));
    for t = 0:d - 1
      values.(sprintf ('bit%d', t)) = b_bits{r * d + t + 1};
    end
    V = net_eval (S, values, L);
    for k = 1:m
      c{k} = V(:, out(k));
    end
  end
end

function b = bits_of (v, m)
  b = cell (1, m);
  for k = 0:m - 1
    b{k + 1} = bitand (v, 2 ^ k) > 0;
  end
end

function v = cells_value (c)
  v = 0;
  for k = 1:numel (c)
    v = v + double (c{k}) * 2 ^ (k - 1);
  end
end

function ok = cells_equal (x, y)
  ok = numel (x) == numel (y);
  for k = 1:numel (x)
    ok = ok && isequal (x{k}, y{k});
  end
end


% Constant multipliers ---------------------------------------------------------

% Row i of the matrix of multiplication by beta, as a mask over b0 .. b(m-1).
function r = constant_rows (beta, p)
  m = deg (p);
  cols = zeros (1, m);
  for j = 0:m - 1
    cols(j + 1) = mulmod (beta, 2 ^ j, p);
  end
  r = zeros (1, m);
  for i = 0:m - 1
    for j = 0:m - 1
      if (bitand (cols(j + 1), 2 ^ i))
        r(i + 1) = r(i + 1) + 2 ^ j;
      end
    end
  end
end

function r = square_rows (p)
  m = deg (p);
  cols = zeros (1, m);
  for j = 0:m - 1
    cols(j + 1) = polymod (2 ^ (2 * j), p);
  end
  r = zeros (1, m);
  for i = 0:m - 1
    for j = 0:m - 1
      if (bitand (cols(j + 1), 2 ^ i))
        r(i + 1) = r(i + 1) + 2 ^ j;
      end
    end
  end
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

% numerator / denominator to two decimal places, halves rounded up.
function s = mean_text (numerator, denominator)
  h = floor ((200 * numerator + denominator) / (2 * denominator));
  s = sprintf ('%d.%02d', floor (h / 100), mod (h, 100));
end


% Karatsuba counts -------------------------------------------------------------

function [na, nx] = karatsuba_counts (m, cutoff, share)
  if (nargin < 3)
    share = false;
  end
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  out = karatsuba (a, b, cutoff, share);
  [na, nx] = count_gates (net_get (), out);
end

% XOR gates of Karatsuba-Ofman on m bits that stops at schoolbook blocks of
% the given size.
function x = xor_split (m, block, share)
  if (m == block)
    x = (m - 1) * (m - 1);
  elseif (share)
    x = 3 * xor_split (m / 2, block, share) + 7 * m / 2 - 3;
  else
    x = 3 * xor_split (m / 2, block, share) + 4 * m - 4;
  end
end

% Rows (m, schoolbook, shared pair all the way down, best split, its block).
function T = chart_karatsuba ()
  T = zeros (6, 5);
  for k = 1:6
    m = 2 ^ k;
    sb = m * m + (m - 1) * (m - 1);
    full = 3 ^ k + xor_split (m, 1, true);
    cand = zeros (k + 1, 2);
    for j = 0:k
      blk = m / 2 ^ j;
      cand(j + 1, :) = [3 ^ j * blk ^ 2 + xor_split(m, blk, true), blk];
    end
    cand = sortrows (cand, [1 2]);
    T(k, :) = [m, sb, full, cand(1, 1), cand(1, 2)];
  end
end


% The GF(256) designs over 0x11d -------------------------------------------------

function D = gf256_designs (P8)
  m = 8;
  D = {};
  net_new ();
  out = reduction (schoolbook (inputs ('a', m), inputs ('b', m)), P8);
  [na, nx] = count_gates (net_get (), out);
  D(end + 1, :) = {'schoolbook and reduction', na, nx, 1, delay_of(net_get (), out)};
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  out = mastrovito (a, b, P8);
  [na, nx] = count_gates (net_get (), out);
  D(end + 1, :) = {'Mastrovito', na, nx, 1, delay_of(net_get (), out)};
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  out = reduction (karatsuba (a, b, 4, true), P8);
  [na, nx] = count_gates (net_get (), out);
  D(end + 1, :) = {'Karatsuba over 4-bit blocks', na, nx, 1, delay_of(net_get (), out)};
  for d = [4 2]
    [S, out] = digit_cell (P8, d);
    [na, nx] = count_gates (S, out);
    D(end + 1, :) = {sprintf('digit-serial, D = %d', d), na, nx, m / d, delay_of(S, out)};
  end
  [S, out] = msb_cell (P8);
  [na, nx] = count_gates (S, out);
  D(end + 1, :) = {'bit-serial, MSB first', na, nx, m, delay_of(S, out)};
  [S, out] = lsb_cell (P8);
  [na, nx] = count_gates (S, out);
  D(end + 1, :) = {'bit-serial, LSB first', na, nx, m, delay_of(S, out)};
end


% The checks -------------------------------------------------------------------

P4 = 19;      % x^4 + x + 1
P8 = 285;     % 0x11d = x^8 + x^4 + x^3 + x^2 + 1
P8_AES = 283; % 0x11b = x^8 + x^4 + x^3 + x + 1

section ('The opening product in GF(16), p(x) = x^4 + x + 1');
a = apow (13, P4);
b = apow (7, P4);
same ('a = alpha^13', word (a, 4), '1101');
same ('b = alpha^7', word (b, 4), '1011');
same ('product before reduction', word (clmul (a, b), 7), '1111111');
n = 0;
for i = 0:3
  for j = 0:3
    if (i + j == 3 && bitand (a, 2 ^ i) && bitand (b, 2 ^ j))
      n = n + 1;
    end
  end
end
same ('copies of x^3 before they cancel', num (n), '3');
same ('x^4 mod p', word (polymod (16, P4), 4), '0011');
same ('x^5 mod p', word (polymod (32, P4), 4), '0110');
same ('x^6 mod p', word (polymod (64, P4), 4), '1100');
c = mulmod (a, b, P4);
same ('reduced product', word (c, 4), '0110');
k = 0;
while (apow (k, P4) ~= c)
  k = k + 1;
end
same ('reduced product as a power of alpha', num (k), '5');


section ('Counting gates and gate delays');
ok = true;
for n = 1:64
  net_new ();
  ids = zeros (1, n);
  for k = 0:n - 1
    ids(k + 1) = inp (sprintf ('x%d', k));
  end
  out = total (ids);
  S = net_get ();
  [na, nx] = count_gates (S, out);
  ok = ok && na == 0 && nx == n - 1 && isequal (S.PATHS{out}, [0, bitlen(n - 1)]);
end
require ('a sum of n bits: n - 1 XOR, depth ceil(log2 n), n = 1 .. 64', ok);
net_new ();
ids = zeros (1, 7);
for k = 0:6
  ids(k + 1) = inp (sprintf ('x%d', k));
end
out = total (ids);
[na, nx] = count_gates (net_get (), out);
same ('XOR gates for a sum of 7 bits', num (nx), '6');
same ('its depth as a tree', delay_of (net_get (), out), '3TX');
chain = inp ('y0');
for k = 1:6
  chain = XOR2 (chain, inp (sprintf ('y%d', k)));
end
same ('its depth as a chain', delay_of (net_get (), chain), '6TX');


section ('The schoolbook product and its reduction');
terms = zeros (1, 7);
for i = 0:3
  for j = 0:3
    terms(i + j + 1) = terms(i + j + 1) + 1;
  end
end
same ('terms in d0 .. d6 for m = 4', jn (terms), '1 2 3 4 3 2 1');
ok = true;
for m = 2:8
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  d = schoolbook (a, b);
  [na, nx] = count_gates (net_get (), d);
  ok = ok && na == m * m && nx == (m - 1) * (m - 1);
end
require ('schoolbook product: m^2 AND and (m-1)^2 XOR, m = 2 .. 8', ok);
stated = {4, '16', '9', 'TA+2TX', P4; 8, '64', '49', 'TA+3TX', P8};
for r = 1:2
  m = stated{r, 1};
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  d = schoolbook (a, b);
  S = net_get ();
  [na, nx] = count_gates (S, d);
  same (sprintf ('product for m = %d: AND gates', m), num (na), stated{r, 2});
  same (sprintf ('product for m = %d: XOR gates', m), num (nx), stated{r, 3});
  same (sprintf ('product for m = %d: delay', m), delay_of (S, d), stated{r, 4});
  require (sprintf ('product for m = %d is right on all %d pairs', m, 2 ^ (2 * m)), ...
           outputs_correct (S, d, m, stated{r, 5}, true));
end
net_new ();
d = zeros (1, 7);
for k = 0:6
  d(k + 1) = inp (sprintf ('d%d', k));
end
c = reduction (d, P4);
names = cell (1, 4);
for pos = 0:3
  parts = {};
  for k = 0:6
    if (bitand (polymod (2 ^ k, P4), 2 ^ pos))
      parts{end + 1} = sprintf ('d%d', k);
    end
  end
  names{pos + 1} = strjoin (parts, '+');
end
same ('reduction, c0', names{1}, 'd0+d4');
same ('reduction, c1', names{2}, 'd1+d4+d5');
same ('reduction, c2', names{3}, 'd2+d5+d6');
same ('reduction, c3', names{4}, 'd3+d6');
[na, nx] = count_gates (net_get (), c);
same ('XOR gates of the reduction for x^4 + x + 1', num (nx), '6');
net_new ();
a = inputs ('a', 4);
b = inputs ('b', 4);
c = reduction (schoolbook (a, b), P4);
S = net_get ();
[na, nx] = count_gates (S, c);
same ('schoolbook and reduction, GF(16): AND gates', num (na), '16');
same ('schoolbook and reduction, GF(16): XOR gates', num (nx), '15');
same ('schoolbook and reduction, GF(16): delay', delay_of (S, c), 'TA+3TX');
require ('schoolbook and reduction is right on all 256 pairs', outputs_correct (S, c, 4, P4));
ok = true;
for m = [2 3 4 6 7]
  p = 2 ^ m + 3;
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  c = reduction (schoolbook (a, b), p);
  S = net_get ();
  [na, nx] = count_gates (S, c);
  ok = ok && irreducible (p) && na == m * m && nx == m * m - 1 && outputs_correct (S, c, m, p);
end
require ('x^m + x + 1, m = 2, 3, 4, 6, 7: m^2 AND and m^2 - 1 XOR', ok);


section ('The Mastrovito matrix');
net_new ();
a = inputs ('a', 4);
b = inputs ('b', 4);
[outs, cols] = mastrovito (a, b, P4);
S = net_get ();
values = struct ();
for k = 0:3
  values.(sprintf ('a%d', k)) = ((0:3)' == k);
  values.(sprintf ('b%d', k)) = false (4, 1);
end
V = net_eval (S, values, 4);
txt = cell (1, 4);
for i = 1:4
  parts = cell (1, 4);
  for j = 1:4
    lanes = V(:, cols{j}(i));
    parts{j} = form (sum (double (lanes') .* 2 .^ (0:3)), 'a');
  end
  txt{i} = strjoin (parts, ' ');
end
same ('row 0 of M(a)', txt{1}, 'a0 a3 a2 a1');
same ('row 1 of M(a)', txt{2}, 'a1 a0+a3 a2+a3 a1+a2');
same ('row 2 of M(a)', txt{3}, 'a2 a1 a0+a3 a2+a3');
same ('row 3 of M(a)', txt{4}, 'a3 a2 a1 a0+a3');
beta = apow (13, P4);
w = cell (1, 4);
c = 0;
for j = 0:3
  col = mulmod (beta, 2 ^ j, P4);
  w{j + 1} = word (col, 4);
  if (bitand (11, 2 ^ j))
    c = bitxor (c, col);
  end
end
same ('columns of M(alpha^13), as words', strjoin (w, ' '), '1101 1001 0001 0010');
same ('M(1101) times 1011', word (c, 4), '0110');
pre = 0;
for n = 1:numel (S.NK)
  if (S.NK(n) == 2 && S.NK(S.NA(n)) ~= 1 && S.NK(S.NB(n)) ~= 1 && S.KEY(n, 2) == 0)
    pre = pre + 1;
  end
end
same ('XOR gates that build M(a)', num (pre), '3');
[na, nx] = count_gates (S, outs);
same ('Mastrovito, GF(16): AND gates', num (na), '16');
same ('Mastrovito, GF(16): XOR gates', num (nx), '15');
same ('Mastrovito, GF(16): delay', delay_of (S, outs), 'TA+3TX');
require ('Mastrovito is right on all 256 pairs', outputs_correct (S, outs, 4, P4));
ok = true;
for m = [2 3 4 6 7]
  p = 2 ^ m + 3;
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  outs = mastrovito (a, b, p);
  S = net_get ();
  [na, nx] = count_gates (S, outs);
  ok = ok && na == m * m && nx == m * m - 1 && outputs_correct (S, outs, m, p);
end
require ('Mastrovito for x^m + x + 1, m = 2, 3, 4, 6, 7: m^2 - 1 XOR', ok);


section ('Bit-serial multipliers');
[S, out] = msb_cell (P4);
[na, nx] = count_gates (S, out);
same ('MSB first, GF(16): AND gates per cycle', num (na), '4');
same ('MSB first, GF(16): XOR gates per cycle', num (nx), '5');
same ('MSB first, GF(16): delay of one cycle', delay_of (S, out), 'max(TA+TX,2TX)');
[S, out] = lsb_cell (P4);
[na, nx] = count_gates (S, out);
same ('LSB first, GF(16): AND gates per cycle', num (na), '4');
same ('LSB first, GF(16): XOR gates per cycle', num (nx), '5');
same ('LSB first, GF(16): delay of one cycle', delay_of (S, out), 'TA+TX');
ta = bits_of (13, 4);
tb = bits_of (11, 4);
tr = run_msb (P4, ta, tb, 4, 1);
w = cell (1, 4);
for i = 1:4
  w{i} = word (cells_value (tr{i}), 4);
end
same ('MSB-first trace of 1101 times 1011', strjoin (w, ' '), '1101 1001 1100 0110');
tr = run_lsb (P4, ta, tb, 4, 1);
wc = cell (1, 4);
wa = cell (1, 4);
for i = 1:4
  wc{i} = word (cells_value (tr{i}{1}), 4);
  wa{i} = word (cells_value (tr{i}{2}), 4);
end
same ('LSB-first trace, c', strjoin (wc, ' '), '1101 0100 0100 0110');
same ('LSB-first trace, A', strjoin (wa, ' '), '1001 0001 0010 0100');
for mp = [4 P4; 8 P8]'
  m = mp(1);
  p = mp(2);
  L = 2 ^ (2 * m);
  [a_bits, b_bits, prod] = patterns (m, p);
  tr = run_msb (p, a_bits, b_bits, m, L);
  require (sprintf ('MSB first is right on all %d pairs, m = %d', L, m), cells_equal (tr{end}, prod));
  tr = run_lsb (p, a_bits, b_bits, m, L);
  require (sprintf ('LSB first is right on all %d pairs, m = %d', L, m), cells_equal (tr{end}{1}, prod));
end
[S, out] = msb_cell (P8);
[na, nx] = count_gates (S, out);
same ('MSB first, GF(256): AND, XOR per cycle', tup (na, nx), '(8, 11)');
[S, out] = lsb_cell (P8);
[na, nx] = count_gates (S, out);
same ('LSB first, GF(256): AND, XOR per cycle', tup (na, nx), '(8, 11)');
ok = true;
for p = [P4 P8 P8_AES 11]
  [S, out] = msb_cell (p);
  [na, nx] = count_gates (S, out);
  ok = ok && na == deg (p) && nx == deg (p) + weight (p) - 2;
end
require ('one cycle costs m AND and m + w - 2 XOR', ok);


section ('Digit-serial multipliers');
[S, out] = digit_cell (P4, 2);
[na, nx] = count_gates (S, out);
same ('D = 2, GF(16): AND gates per cycle', num (na), '8');
same ('D = 2, GF(16): XOR gates per cycle', num (nx), '11');
same ('D = 2, GF(16): delay of one cycle', delay_of (S, out), 'max(TA+2TX,3TX)');
[a_bits, b_bits, prod] = patterns (4, P4);
require ('D = 2 is right on all 256 pairs in two cycles', ...
         cells_equal (run_digit (P4, 2, a_bits, b_bits, 4, 256), prod));
ok = true;
for d = 1:6
  [S, out] = digit_cell (131, d);
  [na, nx] = count_gates (S, out);
  ok = ok && na == 7 * d && nx == 7 * d + 2 * d - 1;
end
require ('x^7 + x + 1, D = 1 .. 6: Dm AND and Dm + 2D - 1 XOR', ok);
ok = true;
for d = 1:7
  [S, out] = digit_cell (P8, d);
  [na, nx] = count_gates (S, out);
  ok = ok && na == 8 * d && nx == 8 * d + 3 * (2 * d - 1);
end
require ('0x11d, D = 1 .. 7: Dm AND and Dm + (w - 2)(2D - 1) XOR', ok);
[a_bits, b_bits, prod] = patterns (8, P8);
for d = [2 4]
  require (sprintf ('D = %d is right on all 65536 pairs of GF(256)', d), ...
           cells_equal (run_digit (P8, d, a_bits, b_bits, 8, 65536), prod));
end


section ('Karatsuba-Ofman splitting');
net_new ();
a = inputs ('a', 2);
b = inputs ('b', 2);
out = karatsuba (a, b, 1, false);
S = net_get ();
[na, nx] = count_gates (S, out);
same ('two bits: AND gates', num (na), '3');
same ('two bits: XOR gates', num (nx), '4');
same ('two bits: delay', delay_of (S, out), 'TA+2TX');
[na, nx] = karatsuba_counts (4, 1);
same ('all the way down, m = 4: AND, XOR', tup (na, nx), '(9, 24)');
[na, nx] = karatsuba_counts (8, 1);
same ('all the way down, m = 8: AND, XOR', tup (na, nx), '(27, 100)');
ok = true;
for k = 1:6
  [na, nx] = karatsuba_counts (2 ^ k, 1);
  ok = ok && na == 3 ^ k && nx == 6 * 3 ^ k - 8 * 2 ^ k + 2;
end
require ('netlists give 3^k AND and 6 3^k - 8 2^k + 2 XOR, k = 1 .. 6', ok);
ok = true;
x = 0;
for k = 1:6
  x = 3 * x + 4 * 2 ^ k - 4;
  ok = ok && x == 6 * 3 ^ k - 8 * 2 ^ k + 2;
end
require ('4m - 4 per level matches the closed form, k = 1 .. 6', ok);
[na, nx] = karatsuba_counts (4, 1, true);
same ('with the shared pair, m = 4: AND, XOR', tup (na, nx), '(9, 23)');
[na, nx] = karatsuba_counts (8, 1, true);
same ('with the shared pair, m = 8: AND, XOR', tup (na, nx), '(27, 94)');
ok = true;
for k = 1:6
  [na, nx] = karatsuba_counts (2 ^ k, 1, true);
  ok = ok && 2 * nx == 11 * 3 ^ k - 14 * 2 ^ k + 3;
end
require ('netlists give (11 3^k - 14 2^k + 3)/2 XOR, k = 1 .. 6', ok);
ok = true;
x = 0;
for k = 1:6
  x = 3 * x + 7 * 2 ^ k / 2 - 3;
  ok = ok && 2 * x == 11 * 3 ^ k - 14 * 2 ^ k + 3;
end
require ('7m/2 - 3 per level matches the closed form, k = 1 .. 6', ok);
[na, nx] = karatsuba_counts (4, 2, true);
same ('shared, one level over 2-bit schoolbook, m = 4', tup (na, nx), '(12, 14)');
[na, nx] = karatsuba_counts (8, 4, true);
same ('shared, one level over 4-bit schoolbook, m = 8', tup (na, nx), '(48, 52)');
[na, nx] = karatsuba_counts (8, 2, true);
same ('shared, two levels over 2-bit schoolbook, m = 8', tup (na, nx), '(36, 67)');
ok = true;
for m = [4 8 16 32]
  for blk = [1 2 4 8]
    for sh = [false true]
      if (blk <= m)
        [na, nx] = karatsuba_counts (m, blk, sh);
        ok = ok && na == 3 ^ (bitlen (m) - bitlen (blk)) * blk * blk && nx == xor_split (m, blk, sh);
      end
    end
  end
end
require ('the split counts match the netlists for m up to 32', ok);
for m = [4 8]
  for sh = [false true]
    net_new ();
    a = inputs ('a', m);
    b = inputs ('b', m);
    out = karatsuba (a, b, 1, sh);
    if (sh)
      extra = ' with the shared pair';
    else
      extra = '';
    end
    if (m == 4)
      p = P4;
    else
      p = P8;
    end
    require (sprintf ('Karatsuba-Ofman%s is right on all %d pairs, m = %d', extra, 2 ^ (2 * m), m), ...
             outputs_correct (net_get (), out, m, p, true));
  end
end
T = chart_karatsuba ();
same ('total gates, schoolbook, m = 2 .. 64', jn (T(:, 2)), '5 25 113 481 1985 8065');
same ('total gates, shared pair all the way down', jn (T(:, 3)), '7 32 121 416 1357 4292');
same ('total gates, best split', jn (T(:, 4)), '5 25 100 353 1168 3725');
same ('block size of the best split', jn (T(:, 5)), '2 4 4 4 4 4');


section ('Systolic arrays');
for mp = [4 P4; 8 P8]'
  m = mp(1);
  p = mp(2);
  net_new ();
  a = inputs ('a', m);
  b = inputs ('b', m);
  c = zeros (1, m);
  for k = 1:m
    c(k) = AND2 (b(m), a(k));
  end
  for i = m - 2:-1:0
    s = tick (c, p);
    for k = 1:m
      g = AND2 (b(i + 1), a(k));
      c(k) = XOR2 (s(k), g);
    end
  end
  S = net_get ();
  [na, nx] = count_gates (S, c);
  if (m == 4)
    same ('unrolled array, GF(16): AND, XOR', tup (na, nx), '(16, 15)');
    same ('unrolled array, GF(16): delay', delay_of (S, c), 'TA+4TX');
    same ('unrolled array with uniform rows, GF(16): XOR', num (m * (m + weight (p) - 2)), '20');
  else
    same ('unrolled array, GF(256): AND, XOR', tup (na, nx), '(64, 77)');
    same ('unrolled array, GF(256): delay', delay_of (S, c), 'TA+11TX');
  end
  require (sprintf ('the unrolled array is right on all %d pairs, m = %d', 2 ^ (2 * m), m), ...
           outputs_correct (S, c, m, p));
end
same ('flip-flops of the pipelined array, m = 4', num (16 + 4 * 3 + 4 * 3 / 2), '34');
same ('flip-flops of the pipelined array, m = 8', num (64 + 8 * 7 + 8 * 7 / 2), '148');
[S, out] = msb_cell (P4);
[F, fout] = msb_cell (P4, true);
same ('delay of one stage', delay_of (S, out), 'max(TA+TX,2TX)');
stream = [13 7; 1 1; 14 14; 5 10];
stages = cell (1, 4);
produced = {};
for t = 0:size (stream, 1) + 3
  nw = cell (1, 4);
  if (t < size (stream, 1))
    av = apow (stream(t + 1, 1), P4);
    bv = apow (stream(t + 1, 2), P4);
    values = merge (lanes_struct ('a', bits_of (av, 4)), lanes_struct ('c', repmat ({false}, 1, 4)));
    values.bit = bitand (bv, 8) > 0;
    V = net_eval (F, values, 1);
    nw{1} = {V(fout), av, bv};
  end
  for r = 1:3
    if (~isempty (stages{r}))
      cv = stages{r}{1};
      av = stages{r}{2};
      bv = stages{r}{3};
      values = merge (lanes_struct ('c', num2cell (cv)), lanes_struct ('a', bits_of (av, 4)));
      values.bit = bitand (bv, 2 ^ (3 - r)) > 0;
      V = net_eval (S, values, 1);
      nw{r + 1} = {V(out), av, bv};
    end
  end
  stages = nw;
  if (~isempty (stages{4}))
    produced{end + 1} = word (value_of (stages{4}{1}), 4);
  end
end
same ('products leaving the pipeline after clocks 4 .. 7', strjoin (produced, ' '), '0110 0100 1101 0001');


section ('Constant multipliers and squarers');
r = constant_rows (apow (14, P4), P4);
f = cell (1, 4);
for i = 1:4
  f{i} = form (r(i), 'b');
end
same ('alpha^14 times b, rows', strjoin (f, ' '), 'b0+b1 b2 b3 b0');
same ('alpha^14: XOR gates', num (naive_cost (r)), '1');
r = constant_rows (apow (13, P4), P4);
for i = 1:4
  f{i} = form (r(i), 'b');
end
same ('alpha^13 times b, rows', strjoin (f, ' '), 'b0+b1+b2 b3 b0 b0+b1');
same ('alpha^13: XOR gates, each row alone', num (naive_cost (r)), '3');
same ('alpha^13: fewest XOR gates', num (minimum_cost (r, 4)), '2');
nv = zeros (1, 15);
mn = zeros (1, 15);
hits = 0;
for k = 0:14
  r = constant_rows (apow (k, P4), P4);
  nv(k + 1) = naive_cost (r);
  mn(k + 1) = minimum_cost (r, 4);
  hits = hits + (greedy_cost (r, 4) == mn(k + 1));
end
same ('GF(16), alpha^0 .. alpha^14: XOR, each row alone', jn (nv), '0 1 2 3 5 5 5 6 6 8 9 8 6 3 1');
same ('GF(16), alpha^0 .. alpha^14: fewest XOR', jn (mn), '0 1 2 3 4 5 4 4 4 4 5 4 3 2 1');
same ('constants where the greedy pass finds the fewest', num (hits), '12');
r = square_rows (P4);
for i = 1:4
  f{i} = form (r(i), 'b');
end
same ('squarer for x^4 + x + 1, rows', strjoin (f, ' '), 'b0+b2 b2 b1+b3 b3');
same ('squarer for x^4 + x + 1: XOR gates', num (naive_cost (r)), '2');
same ('(alpha^13)^2', word (mulmod (apow (13, P4), apow (13, P4), P4), 4), '1110');
sq = {P8, '20', '12', '10'; P8_AES, '21', '13', '10'};
for i = 1:2
  p = sq{i, 1};
  r = square_rows (p);
  ones_ = 0;
  for j = 1:8
    ones_ = ones_ + weight (r(j));
  end
  tag = sprintf ('0x%x', p);
  same (sprintf ('squarer for %s: ones in the matrix', tag), num (ones_), sq{i, 2});
  same (sprintf ('squarer for %s: XOR, each row alone', tag), num (naive_cost (r)), sq{i, 3});
  same (sprintf ('squarer for %s: XOR after the greedy pass', tag), num (greedy_cost (r, 8)), sq{i, 4});
end
same ('GF(256): XOR gates to multiply by alpha', num (naive_cost (constant_rows (2, P8))), '3');
nv = zeros (1, 254);
gr = zeros (1, 254);
for beta = 2:255
  r = constant_rows (beta, P8);
  nv(beta - 1) = naive_cost (r);
  gr(beta - 1) = greedy_cost (r, 8);
end
same ('GF(256), the 254 constants: fewest XOR, each row alone', num (min (nv)), '3');
same ('GF(256), the 254 constants: most XOR, each row alone', num (max (nv)), '39');
same ('GF(256), the 254 constants: mean XOR, each row alone', mean_text (sum (nv), 254), '24.22');
same ('GF(256), the 254 constants: most XOR after the greedy pass', num (max (gr)), '20');
same ('GF(256), the 254 constants: mean XOR after the greedy pass', mean_text (sum (gr), 254), '14.95');


section ('Sizes in GF(2^8)');
ok = true;
for k = 1:7
  ok = ok && ~irreducible (256 + 2 ^ k + 1);
end
require ('x^8 + x^k + 1 is reducible for k = 1 .. 7', ok);
require ('0x11d and 0x11b are irreducible', irreducible (P8) && irreducible (P8_AES));
red = {P8, '4 4 4 4 5 4 3', '28'; P8_AES, '4 4 4 4 5 4 4', '29'};
for i = 1:2
  p = red{i, 1};
  tag = sprintf ('0x%x', p);
  wts = zeros (1, 7);
  for k = 8:14
    wts(k - 7) = weight (polymod (2 ^ k, p));
  end
  same (sprintf ('ones in x^8 .. x^14 mod %s', tag), jn (wts), red{i, 2});
  same (sprintf ('XOR gates of the reduction by %s', tag), num (sum (wts)), red{i, 3});
  net_new ();
  d = zeros (1, 15);
  for k = 0:14
    d(k + 1) = inp (sprintf ('d%d', k));
  end
  c = reduction (d, p);
  [na, nx] = count_gates (net_get (), c);
  same (sprintf ('the same count from the netlist, %s', tag), num (nx), red{i, 3});
end
same ('x^12 mod 0x11d', form (polymod (2 ^ 12, P8), 'x'), 'x0+x2+x3+x6+x7');
stated = {'64 77 1 TA+6TX', '64 77 1 TA+6TX', '48 80 1 TA+7TX', '32 53 2 TA+5TX', ...
          '16 25 4 TA+3TX', '8 11 8 max(TA+TX,2TX)', '8 11 8 TA+TX'};
D = gf256_designs (P8);
for i = 1:size (D, 1)
  same (sprintf ('%s: AND, XOR, cycles, delay', D{i, 1}), ...
        sprintf ('%d %d %d %s', D{i, 2}, D{i, 3}, D{i, 4}, D{i, 5}), stated{i});
end
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
out = reduction (schoolbook (a, b), P8);
require ('schoolbook and reduction is right on all 65536 pairs', outputs_correct (net_get (), out, 8, P8));
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
out = mastrovito (a, b, P8);
require ('Mastrovito is right on all 65536 pairs', outputs_correct (net_get (), out, 8, P8));
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
out = reduction (karatsuba (a, b, 4, true), P8);
require ('Karatsuba over 4-bit blocks is right on all 65536 pairs', outputs_correct (net_get (), out, 8, P8));


section ('Where the delays come from');
net_new ();
a = inputs ('a', 4);
b = inputs ('b', 4);
c = zeros (1, 4);
for k = 1:4
  c(k) = AND2 (b(4), a(k));
end
after = {delay_of(net_get (), c)};
for i = [2 1 0]
  s = tick (c, P4);
  for k = 1:4
    g = AND2 (b(i + 1), a(k));
    c(k) = XOR2 (s(k), g);
  end
  after{end + 1} = delay_of (net_get (), c);
end
same ('unrolled array, GF(16): latest arrival after each row', strjoin (after, ' '), 'TA TA+2TX TA+3TX TA+4TX');
reach = [];
for k = 0:14
  if (bitand (polymod (2 ^ k, P8), 16))
    reach(end + 1) = k;
  end
end
names = cell (1, numel (reach));
terms = zeros (1, numel (reach));
for i = 1:numel (reach)
  names{i} = sprintf ('d%d', reach(i));
  terms(i) = sum ((0:7) <= reach(i) & reach(i) - (0:7) < 8);
end
same ('0x11d: the d_k that reach c4', strjoin (names, ' '), 'd4 d8 d9 d10 d14');
same ('terms in d4 d8 d9 d10 d14, m = 8', jn (terms), '5 7 6 5 1');
same ('AND outputs that reach c4, and levels of one tree over them', ...
      sprintf ('%d %d', sum (terms), ceil (log2 (sum (terms)))), '24 5');
same ('c4: total weight 2^t of d4 d8 d9 d10 d14', num (sum (2 .^ ceil (log2 (terms)))), '33');
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
c = reduction (schoolbook (a, b), P8);
same ('schoolbook and reduction, 0x11d: delay of c4', delay_of (net_get (), c(5)), 'TA+6TX');
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
[outs, cols] = mastrovito (a, b, P8);
S = net_get ();
deep = 0;
for j = 1:8
  deep = max (deep, max (S.KEY(cols{j}, 1)));
end
same ('Mastrovito, 0x11d: most XOR gates in front of an entry of M(a)', num (deep), '4');
net_new ();
ax = inputs ('a', 8);
s = inputs ('c', 8);
depth = zeros (1, 5);
for t = 1:4
  S = net_get ();
  depth(t) = S.KEY(ax(5), 1);
  ax = tick (ax, P8);
  s = tick (s, P8);
end
S = net_get ();
depth(5) = S.KEY(s(5), 1);
same ('D = 4, 0x11d: XOR gates in front of bit 4 of a, ax, ax^2, ax^3, x^4 c', jn (depth), '0 1 2 3 3');
net_new ();
a = inputs ('a', 8);
b = inputs ('b', 8);
d = karatsuba (a, b, 4, true);
same ('Karatsuba over 4-bit blocks, before reduction: delay', delay_of (net_get (), d), 'TA+5TX');
same ('log2 3, the exponent of the recursion', sprintf ('%.3f', log2 (3)), '1.585');
D = gf256_designs (P8);
same ('GF(256) designs, AND plus XOR', jn (cell2mat (D(:, 2))' + cell2mat (D(:, 3))'), '141 141 128 85 41 19 19');


section ('Worked examples and exercises');
a6 = apow (6, P4);
a9 = apow (9, P4);
same ('alpha^6 and alpha^9 as words', [word(a6, 4), ' ', word(a9, 4)], '1100 1010');
tr = run_msb (P4, bits_of (a6, 4), bits_of (a9, 4), 4, 1);
w = cell (1, 4);
for i = 1:4
  w{i} = word (cells_value (tr{i}), 4);
end
same ('MSB-first trace of 1100 times 1010', strjoin (w, ' '), '1100 1011 1001 0001');
a = 13;
b = 11;
p0 = clmul (bitand (a, 3), bitand (b, 3));
p2 = clmul (bitshift (a, -2), bitshift (b, -2));
p1 = clmul (bitxor (bitand (a, 3), bitshift (a, -2)), bitxor (bitand (b, 3), bitshift (b, -2)));
mid = bitxor (bitxor (p1, p0), p2);
same ('split of 1101 times 1011: P0, P1, P2', [word(p0, 3), ' ', word(p1, 3), ' ', word(p2, 3)], '011 010 110');
same ('split of 1101 times 1011: P1 + P0 + P2', word (mid, 3), '111');
same ('split of 1101 times 1011: P0 + x^2 middle + x^4 P2', word (bitxor (bitxor (p0, mid * 4), p2 * 16), 7), '1111111');
r = constant_rows (apow (5, P4), P4);
f = cell (1, 4);
for i = 1:4
  f{i} = form (r(i), 'b');
end
same ('alpha^5 times b, rows', strjoin (f, ' '), 'b2+b3 b0+b2 b0+b1+b3 b1+b2');
same ('alpha^5: XOR each row alone, fewest, greedy', ...
      sprintf ('%d %d %d', naive_cost (r), minimum_cost (r, 4), greedy_cost (r, 4)), '5 5 5');
r = square_rows (P8);
f = cell (1, 8);
for i = 1:8
  f{i} = form (r(i), 'b');
end
same ('squarer for 0x11d, rows', strjoin (f, ' '), ...
      'b0+b4+b6+b7 b7 b1+b4+b5+b6 b4+b6 b2+b4+b5+b7 b5 b3+b5+b6 b6');
same ('squarer for 0x11d: rows holding both b4 and b6', jn (find (bitand (r, 80) == 80) - 1), '0 2 3');
sizes = [1 2 4 8 16];
pairs = cell (1, 5);
tot = zeros (1, 5);
for i = 1:5
  [na, nx] = karatsuba_counts (16, sizes(i), true);
  pairs{i} = tup (na, nx);
  tot(i) = na + nx;
end
same ('m = 16, AND and XOR for blocks 1 2 4 8 16', strjoin (pairs, ' '), ...
      '(81, 335) (108, 254) (144, 209) (192, 200) (256, 225)');
same ('m = 16, total gates for blocks 1 2 4 8 16', jn (tot), '416 362 353 392 481');
tr = run_lsb (P4, bits_of (a6, 4), bits_of (a9, 4), 4, 1);
wc = cell (1, 4);
wa = cell (1, 4);
for i = 1:4
  wc{i} = word (cells_value (tr{i}{1}), 4);
  wa{i} = word (cells_value (tr{i}{2}), 4);
end
same ('LSB-first trace of 1100 times 1010, c', strjoin (wc, ' '), '0000 1011 1011 0001');
same ('LSB-first trace of 1100 times 1010, A', strjoin (wa, ' '), '1011 0101 1010 0111');
net_new ();
ia = inputs ('a', 3);
ib = inputs ('b', 3);
[outs, cols] = mastrovito (ia, ib, 11);
S = net_get ();
values = struct ();
for k = 0:2
  values.(sprintf ('a%d', k)) = ((0:2)' == k);
  values.(sprintf ('b%d', k)) = false (3, 1);
end
V = net_eval (S, values, 3);
txt = cell (1, 3);
for i = 1:3
  parts = cell (1, 3);
  for j = 1:3
    lanes = V(:, cols{j}(i));
    parts{j} = form (sum (double (lanes') .* 2 .^ (0:2)), 'a');
  end
  txt{i} = strjoin (parts, ' ');
end
same ('x^3 + x + 1: rows of M(a)', strjoin (txt, ' | '), 'a0 a2 a1 | a1 a0+a2 a1+a2 | a2 a1 a0+a2');
[na, nx] = count_gates (S, outs);
same ('x^3 + x + 1: AND, XOR', tup (na, nx), '(9, 8)');
same ('x^3 + x + 1: delay', delay_of (S, outs), 'TA+3TX');
c = 0;
steps = cell (1, 2);
for r = [1 0]
  c = bitxor (bitxor (mulmod (c, 4, P4), bitand (bitshift (b, -2 * r), 1) * a), ...
              bitand (bitshift (b, -(2 * r + 1)), 1) * mulmod (a, 2, P4));
  steps{2 - r} = word (c, 4);
end
require ('D = 2: the digit cell gives the same product', ...
         cells_value (run_digit (P4, 2, bits_of (a, 4), bits_of (b, 4), 4, 1)) == c);
same ('D = 2 trace of 1101 times 1011', strjoin (steps, ' '), '1001 0110');
[na, nx] = karatsuba_counts (32, 1);
same ('m = 32, all the way down: AND, XOR', tup (na, nx), '(243, 1204)');
[na, nx] = karatsuba_counts (32, 1, true);
same ('m = 32, with the shared pair: AND, XOR', tup (na, nx), '(243, 1114)');
r = constant_rows (apow (10, P4), P4);
f = cell (1, 4);
for i = 1:4
  f{i} = form (r(i), 'b');
end
same ('alpha^10 times b, rows', strjoin (f, ' '), 'b0+b2+b3 b0+b1+b2 b0+b1+b2+b3 b1+b2+b3');
same ('alpha^10: XOR each row alone, fewest', sprintf ('%d %d', naive_cost (r), minimum_cost (r, 4)), '9 5');
same ('flip-flops of the pipelined array, m = 16', num (16 * 16 + 16 * 15 + 16 * 15 / 2), '616');
[S, out] = msb_cell (P8_AES);
[na, nx] = count_gates (S, out);
same ('MSB first, 0x11b: AND, XOR per cycle', tup (na, nx), '(8, 11)');

printf ('\nAll chapter 41 numbers reproduced.\n');
