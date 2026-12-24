% Reproduce the numbers in chapter 67 of Error Correction Coding,
% "Key-Equation Solver Architectures", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch67_key_equation_solver_architectures.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch67_key_equation_solver_architectures.py and
% prints the same lines, which tools/compare-routes.sh checks. Elements of a field are
% printed as exponents of alpha, with "zero" for the element 0. A polynomial is a row
% with the constant term first. Each model of a circuit runs many words at the same
% time, one word to a row, and holds one column for each register. The rules of the
% hardware counts are the ones stated in the Python route.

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

% The field in use. EX(i + 1) is alpha^i and LG(v + 1) is the exponent of v.

function use_field (m, modulus)
  global Q EX LG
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
end

function r = a_to (i)
  global Q EX
  r = reshape (EX(mod (i, Q - 1) + 1), size (i));
end

function r = mul (a, b)
  global LG
  la = reshape (LG(a + 1), size (a));
  lb = reshape (LG(b + 1), size (b));
  r = a_to (la + lb) .* (a != 0) .* (b != 0);
end

function r = inv_of (a)
  global LG
  r = a_to (-reshape (LG(a + 1), size (a)));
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

function n = levels (signals)
  n = 0;
  while (2 ^ n < signals)
    n++;
  end
end

function r = pick (mask, a, b)
  % the row of a where the mask is 1, the row of b where it is 0
  r = mask .* a + (1 - mask) .* b;
end

function r = product (P, R)
  r = zeros (rows (P), columns (P) + columns (R) - 1);
  for i = 1:columns (P)
    for j = 1:columns (R)
      r(:, i + j - 1) = bitxor (r(:, i + j - 1), mul (P(:, i), R(:, j)));
    end
  end
end

function v = value (P, z)
  v = zeros (rows (P), 1);
  for i = columns (P):-1:1
    v = bitxor (mul (v, z), P(:, i));
  end
end

function v = slope (P, z)
  D = P(:, 2:end);
  D(:, 2:2:end) = 0;
  v = value (D, z);
end

function s = syndromes (places, values, t, b)
  s = zeros (1, 2 * t);
  for j = 0:2 * t - 1
    for i = 1:numel (places)
      s(j + 1) = bitxor (s(j + 1), mul (values(i), a_to (places(i) * (b + j))));
    end
  end
end

function d = tree (C, S, n, width)
  d = zeros (rows (S), 1);
  for i = 0:min (n + 1, width) - 1
    d = bitxor (d, mul (C(:, i + 1), S(:, n - i + 1)));
  end
end

function [C, L] = with_inverse (S)
  w = rows (S);
  m = columns (S);
  C = B = [ones(w, 1), zeros(w, m)];
  binv = ones (w, 1);
  L = zeros (w, 1);
  for n = 0:m - 1
    d = tree (C, S, n, m + 1);
    q = mul (d, binv);
    old = C;
    xb = [zeros(w, 1), B(:, 1:end - 1)];
    C = bitxor (C, mul (q, xb));
    longer = (d != 0) & (2 * L <= n);
    L = pick (longer, n + 1 - L, L);
    B = pick (longer, old, xb);
    binv = pick (longer, inv_of (d), binv);
  end
end

function [C, L, kappa, seen, trace] = ibm (S, width)
  w = rows (S);
  C = B = [ones(w, 1), zeros(w, width - 1)];
  g = kappa = ones (w, 1);
  L = zeros (w, 1);
  seen = zeros (size (S));
  trace = {};
  for n = 0:columns (S) - 1
    d = tree (C, S, n, width);
    seen(:, n + 1) = d;
    used = g;
    kappa = mul (kappa, g);
    old = C;
    xb = [zeros(w, 1), B(:, 1:end - 1)];
    C = bitxor (mul (g, C), mul (d, xb));
    longer = (d != 0) & (2 * L <= n);
    L = pick (longer, n + 1 - L, L);
    B = pick (longer, old, xb);
    g = pick (longer, d, g);
    trace{end + 1} = {d(1), used(1), C(1, :), B(1, :), g(1), L(1)};
  end
end

function [D, k, seen, trace] = array (D, T, clocks)
  w = rows (D);
  g = ones (w, 1);
  k = zeros (w, 1);
  seen = zeros (w, clocks);
  trace = {{D(1, :), T(1, :), g(1), k(1)}};
  for n = 1:clocks
    d0 = D(:, 1);
    down = [D(:, 2:end), zeros(w, 1)];
    seen(:, n) = d0;
    D = bitxor (mul (g, down), mul (d0, T));
    swap = (d0 != 0) & (k >= 0);
    T = pick (swap, down, T);
    g = pick (swap, d0, g);
    k = pick (swap, -k - 1, k + 1);
    trace{end + 1} = {D(1, :), T(1, :), g(1), k(1)};
  end
end

function [D, k, seen, trace] = ribm (S)
  t = columns (S) / 2;
  start = [S, zeros(rows (S), t), ones(rows (S), 1)];
  [D, k, seen, trace] = array (start, start, 2 * t);
end

function [D, k, seen, trace] = euclid_array (S)
  t = columns (S) / 2;
  start = [fliplr(S), zeros(rows (S), t), ones(rows (S), 1)];
  [D, k, seen, trace] = array (start, zeros (size (start)), 2 * t);
end

function [C, O, regs, clocks] = tree_design (S)
  t = columns (S) / 2;
  w = rows (S);
  ring = S;
  C = B = [ones(w, 1), zeros(w, t)];
  g = ones (w, 1);
  L = zeros (w, 1);
  O = zeros (w, t);
  clocks = 0;
  for n = 0:3 * t - 1
    % c_i meets S_(n + 1 - i), which stands i places behind the front of the ring
    reach = t;
    if (n >= 2 * t)
      reach = n - 2 * t;
    end
    d = zeros (w, 1);
    for i = 0:reach
      d = bitxor (d, mul (C(:, i + 1), ring(:, mod (-i, 2 * t) + 1)));
    end
    clocks++;
    ring = [ring(:, 2:end), ring(:, 1)];
    if (n >= 2 * t)
      O(:, n - 2 * t + 1) = d;
      continue;
    end
    old = C;
    xb = [zeros(w, 1), B(:, 1:end - 1)];
    C = bitxor (mul (g, C), mul (d, xb));
    longer = (d != 0) & (2 * L <= n);
    L = pick (longer, n + 1 - L, L);
    B = pick (longer, old, xb);
    g = pick (longer, d, g);
  end
  regs = columns (ring) + columns (C) + columns (B) + columns (O) + 1;
end

function E = split_array (S)
  t = columns (S) / 2;
  w = rows (S);
  D = T = S;
  C = B = [ones(w, 1), zeros(w, t)];
  g = ones (w, 1);
  k = zeros (w, 1);
  for n = 1:2 * t
    d0 = D(:, 1);
    down = [D(:, 2:end), zeros(w, 1)];
    xb = [zeros(w, 1), B(:, 1:end - 1)];
    new = bitxor (mul (g, C), mul (d0, xb));
    D = bitxor (mul (g, down), mul (d0, T));
    swap = (d0 != 0) & (k >= 0);
    B = pick (swap, C, xb);
    T = pick (swap, down, T);
    g = pick (swap, d0, g);
    k = pick (swap, -k - 1, k + 1);
    C = new;
  end
  E = [D(:, 1:t), C];
end

% The symbol-serial Euclidean array. One row of the state matrices holds one cell.
% Modes: 0 pass, 1 cross, 2 shift.

function [pairs, times, regs] = stream (words, t)
  c = 2 * t;
  one = two = zeros (c, 4);
  a = b = mode = swap = f1 = f2 = zeros (c, 1);
  g1 = g2 = zeros (c, 2);
  frame = 2 * t + 1;
  count = rows (words);
  pairs = zeros (0, 2 * t + 1);
  times = [];
  place = -1;
  held = zeros (1, 2 * t + 1);
  for clock = 1:frame * count + 5 * t + 1
    if (f2(c))
      place = 0;
      side = 1 + (g2(c, 2) < t);
    end
    if (place >= 0 && place <= t)
      if (place < t)
        held(t - place) = two(c, side);
      end
      held(2 * t + 1 - place) = two(c, side + 2);
      if (place == t)
        pairs(end + 1, :) = held;
        times(end + 1) = clock;
      end
      place++;
    end
    w = floor ((clock - 1) / frame);
    i = mod (clock - 1, frame);
    q = 0;
    if (i < 2 * t && w < count)
      q = words(w + 1, 2 * t - i);
    end
    row = [i == 0, q, 0, i == 2 * t; two(1:c - 1, :)];
    start = [i == 0; f2(1:c - 1)];
    deg = [2 * t, 2 * t - 1; g2(1:c - 1, :)];
    swap = pick (start, (deg(:, 1) >= t) & (deg(:, 2) >= t) & (deg(:, 1) < deg(:, 2)), swap);
    row = pick (swap, row(:, [2, 1, 4, 3]), row);
    deg = pick (swap .* start, deg(:, [2, 1]), deg);
    rest = row .* (1 - start);
    cross = [bitxor(mul (b, rest(:, 1)), mul (a, rest(:, 2))), one(:, 2), ...
             bitxor(mul (b, rest(:, 3)), mul (a, rest(:, 4))), one(:, 4)];
    shift = [one(:, 1), rest(:, 2), one(:, 3), rest(:, 4)];
    two = pick (mode == 1, cross, pick (mode == 2, shift, one));
    one = row;
    f2 = f1;
    f1 = start;
    a = pick (start, row(:, 1), a);
    b = pick (start, row(:, 2), b);
    idle = (deg(:, 1) < t) | (deg(:, 2) < t);
    next = pick (idle, 0, pick (b == 0, 2, 1));
    deg(:, 1) -= start .* (next == 1);
    deg(:, 2) -= start .* (next == 2);
    mode = pick (start, next, mode);
    g2 = g1;
    g1 = pick (start, deg, g1);
  end
  pairs = pairs(1:count, :);
  times = times(1:count);
  regs = columns (one) + columns (two) + 2;
end

function [om, la, used, trace] = partial_steps (S)
  t = columns (S) / 2;
  n = rows (S);
  w = 2 * t + 2;
  z = zeros (n, 1);
  r = zeros (n, w);
  r(:, 2 * t + 1) = 1;
  q = [z, S, z];
  lam = zeros (n, w);
  mu = zeros (n, w);
  mu(:, 2) = 1;
  dr = z + 2 * t;
  dq = z + 2 * t - 1;
  used = z;
  trace = {};
  for step = 1:2 * t
    act = (dr >= t) & (dq >= t);
    used += act;
    sw = act & (dr < dq);
    [r, q] = deal (pick (sw, q, r), pick (sw, r, q));
    [lam, mu] = deal (pick (sw, mu, lam), pick (sw, lam, mu));
    [dr, dq] = deal (pick (sw, dq, dr), pick (sw, dr, dq));
    a = r(:, 2 * t + 1);
    b = q(:, 2 * t + 1);
    shift = act & (b == 0);
    cross = act & (b != 0);
    r2 = bitxor (mul (b, r), mul (a, q));
    l2 = bitxor (mul (b, lam), mul (a, mu));
    r = pick (cross, [z, r2(:, 1:end - 1)], r);
    lam = pick (cross, [z, l2(:, 1:end - 1)], lam);
    q = pick (shift, [z, q(:, 1:end - 1)], q);
    mu = pick (shift, [z, mu(:, 1:end - 1)], mu);
    dr -= cross;
    dq -= shift;
    trace{end + 1} = {a(1), b(1), dr(1), dq(1)};
  end
  r = pick (dq < t, q, r);
  lam = pick (dq < t, mu, lam);
  om = r(:, t + 2:2 * t + 1);
  la = lam(:, t + 2:2 * t + 2);
end

function [d, clocks] = folded (s, cells)
  t = numel (s) / 2;
  d = [s, zeros(1, t), 1];
  th = d;
  g = 1;
  k = clocks = 0;
  total = 3 * t + 1;
  for n = 1:2 * t
    d0 = d(1);
    swap = d0 != 0 && k >= 0;
    for first = 1:cells:total
      group = first:min (first + cells - 1, total);
      more = [d, 0];
      old = more(group + 1);
      d(group) = bitxor (mul (g, old), mul (d0, th(group)));
      if (swap)
        th(group) = old;
      end
      clocks++;
    end
    if (swap)
      g = d0;
      k = -k - 1;
    else
      k++;
    end
  end
end

function ok = forney (S, lam, om, power, b, count)
  back = zeros (size (S));
  for p = 0:count - 1
    z = a_to (-p);
    hit = value (lam, z) == 0;
    if (! any (hit))
      continue;
    end
    y = mul (value (om, z), inv_of (slope (lam, z)));
    y = hit .* mul (y, a_to (p * (1 - b - power)));
    for j = 0:columns (S) - 1
      back(:, j + 1) = bitxor (back(:, j + 1), mul (y, a_to (p * (b + j))));
    end
  end
  ok = isequal (back, S);
end

function ok = multiple (P, R)
  % is each row of P a nonzero multiple of the same row of R?
  [~, at] = max (R != 0, [], 2);
  here = sub2ind (size (R), (1:rows (R))', at);
  c = mul (P(here), inv_of (R(here)));
  ok = all (P(here) != 0) && isequal (P, mul (c, R));
end

function two_errors ()
  s = syndromes ([3, 10], a_to ([5, 9]), 2, 1);

  section ('Two symbol errors, the update without inversion');
  same ('syndromes', names (s), '5 10 4 10');
  [c, L, kappa, ~, tr] = ibm (s, 3);
  stated = {'5', '0', '0 5 zero', '0 zero zero', '5 1';
            'zero', '5', '5 10 zero', 'zero 0 zero', '5 1';
            '6', '5', '10 0 6', '5 10 zero', '6 2';
            '10', '6', '1 13 14', 'zero 5 10', '6 2'};
  for n = 1:4
    row = tr{n};
    same (sprintf ('clock %d: discrepancy', n), names (row{1}), stated{n, 1});
    same (sprintf ('clock %d: multiplier gamma in use', n), names (row{2}), stated{n, 2});
    same (sprintf ('clock %d: register', n), names (row{3}), stated{n, 3});
    same (sprintf ('clock %d: helper', n), names (row{4}), stated{n, 4});
    same (sprintf ('clock %d: gamma and length after the clock', n), sprintf ('%s %d', names (row{5}), row{6}), stated{n, 5});
  end
  same ('product of the four gammas', names (kappa), '1');
  same ('register divided by its constant term', names (mul (c, inv_of (c(1)))), '0 12 13');
  c61 = with_inverse (s);
  same ('register of chapter 61', names (c61(1:3)), '0 12 13');

  section ('The discrepancy row and the regular array for the same word');
  full = product (a_to ([0, 12, 13]), s);
  same ('locator times syndromes', names (full), '5 4 zero zero 12 8');
  for root = [12, 5]
    pair = [value(full(1:2), a_to (root)), value(full(5:6), a_to (root))];
    want = '2 14';
    if (root == 5)
      want = '6 1';
    end
    same (sprintf ('low part and high part at the root %d', root), names (pair), want);
  end
  [d, ~, ~, tr] = ribm (s);
  want = {'5 10 4 10 zero zero 0', 'zero 1 13 0 zero 0 5', '6 3 5 zero 5 10 zero', '10 zero 1 10 0 6 zero', ...
          '13 9 1 13 14 zero zero'};
  for n = 0:4
    same (sprintf ('after clock %d: upper registers', n), names (tr{n + 1}{1}), want{n + 1});
  end
  want = {'5 10 4 10 zero zero 0', '10 4 10 zero zero 0 zero', '10 4 10 zero zero 0 zero', '3 5 zero 5 10 zero zero', ...
          '3 5 zero 5 10 zero zero'};
  for n = 0:4
    same (sprintf ('after clock %d: lower registers', n), names (tr{n + 1}{2}), want{n + 1});
  end
  same ('gamma before each clock and at the end', names (cellfun (@(r) r{3}, tr)), '0 5 5 6 6');
  same ('counter k', cellfun (@(r) r{4}, tr), '0 -1 0 -1 0');
  y = mul (mul (value (d(1:2), a_to (12)), inv_of (slope (d(3:5), a_to (12)))), a_to (-12));
  same ('value at position 3 from the high part', names (y), '5');
  y = mul (mul (value (d(1:2), a_to (5)), inv_of (slope (d(3:5), a_to (5)))), a_to (-40));
  same ('value at position 10 from the high part', names (y), '9');

  section ('The Euclidean forms for the same word');
  [om, la, ~, tr] = partial_steps (s);
  want = {'0 10 3 3', '4 10 2 3', '10 4 2 2', '3 4 1 2'};
  for n = 1:4
    row = tr{n};
    same (sprintf ('cell %d: leading coefficients and degrees', n), ...
          sprintf ('%s %d %d', names ([row{1}, row{2}]), row{3}, row{4}), want{n});
  end
  same ('evaluator and locator', names ([om, la]), '1 0 11 8 9');
  [~, ~, ~, tr] = euclid_array (s);
  want = {'10 4 10 5 zero zero 0', '4 10 5 zero zero 0 zero', '4 3 9 zero 10 4 zero', '3 9 9 5 14 4 zero', ...
          '0 1 9 8 11 zero zero'};
  for n = 0:4
    same (sprintf ('array after clock %d: upper registers', n), names (tr{n + 1}{1}), want{n + 1});
  end
  same ('counter k', cellfun (@(r) r{4}, tr), '0 -1 0 -1 0');
end

function every_word ()
  section ('All 65536 sets of four syndromes over GF(16)');
  w = (0:65535)';
  S = [mod(w, 16), mod(floor (w / 16), 16), mod(floor (w / 256), 16), floor(w / 4096)];
  [c61, L] = with_inverse (S);
  [C, l2, kappa, seen] = ibm (S, 5);
  require ('the register is the product of the gammas times the one of chapter 61', ...
           isequal (L, l2) && isequal (C, mul (kappa, c61)) && all (kappa != 0));
  [short, l3] = ibm (S, 3);
  fits = L <= 2;
  require ('t + 1 places are enough while the length is at most t', ...
           isequal (l3 <= 2, fits) && isequal (short(fits, :), C(fits, 1:3)));
  big = product (C, [S, zeros(65536, 2), ones(65536, 1)]);
  [D, k, zeros_] = ribm (S);
  require ('the array holds the coefficients of C(S + x^(3t)) from x^(2t) up', isequal (D, big(:, 5:11)));
  require ('cell 0 shows each discrepancy and k ends at 2t - 2L', isequal (zeros_, seen) && isequal (k, 4 - 2 * L));
  omega = product (C, S)(:, 1:2);
  [Ct, Ot, regs, clocks] = tree_design (S);
  require ('L at most t: the tree design has locator and evaluator after 3t clocks', ...
           isequal (Ct(fits, :), C(fits, 1:3)) && isequal (Ot(fits, :), omega(fits, :)) && regs == 13 && clocks == 6);
  E = split_array (S);
  require ('L at most t: 2t discrepancy cells and t + 1 register cells agree', isequal (E(fits, :), D(fits, 1:5)));
  found = zeros (65536, 1);
  for z = 1:15
    found += value (C, z) == 0;
  end
  top = C(sub2ind (size (C), w + 1, L + 1));
  good = fits & top != 0 & found == L;
  same ('accepted, too long, short degree, zeros missing', ...
        [sum(good), sum(! fits), sum(fits & top == 0), sum(fits & top != 0 & found != L)], '23851 3855 3630 34200');
  [e, ke] = euclid_array (S);
  up = [e(:, 5), e(:, 4), e(:, 3)];
  low = [e(:, 2), e(:, 1)];
  A = [zeros(65536, 2), C(:, 1:3), zeros(65536, 2)];
  B = [zeros(65536, 2), omega];
  W1 = zeros (65536, 3);
  W2 = zeros (65536, 2);
  for v = 0:2
    at = L == v;
    W1(at, :) = A(at, v + 1:v + 3);
    W2(at, :) = B(at, v + 1:v + 2);
  end
  require ('Euclidean array: multiples of locator and evaluator, accepted words', ...
           all (ke(good) >= 0) && multiple ([up, low](good, :), [W1, W2](good, :)));
  [om, la, used] = partial_steps (S);
  require ('partial steps: the same in at most 2t cells, accepted words', ...
           all (used(good) <= 4) && multiple ([la, om](good, :), [C(:, 1:3), omega](good, :)));
  same ('Euclidean array: accepted, k below 0, others', ...
        [sum(ke >= 0 & good), sum(ke < 0), sum(ke >= 0 & ! good)], '23851 3855 37830');
  same ('words with k below 0 that also have L above t', sum (ke < 0 & L > 2), 225);
  hits = zeros (65536, 1);
  for z = 1:15
    hits += value (up, z) == 0;
  end
  require ('accepted exactly when k is at least 0 and t - k/2 zeros are found', ...
           isequal (ke >= 0 & any (up, 2) & hits == 2 - ke / 2, good));
  G = S(good, :);
  ok = true (1, 4);
  for b = [0, 1, 7]
    ok(1) = ok(1) && forney (G, C(good, :), omega(good, :), 0, b, 15);
    ok(2) = ok(2) && forney (G, D(good, 3:5), D(good, 1:2), 4, b, 15);
    ok(3) = ok(3) && forney (G, up(good, :), low(good, :), 0, b, 15);
    ok(4) = ok(4) && forney (G, la(good, :), om(good, :), 0, b, 15);
  end
  require ('Forney with the low part returns every accepted word, b = 0, 1, 7', ok(1));
  require ('Forney with the high part of the array does too', ok(2));
  require ('Forney with the Euclidean array does too', ok(3));
  require ('Forney with the partial steps does too', ok(4));
end

function longer_codes ()
  section ('Three errors, and a long code');
  S = zeros (1, 6);
  v = 0;
  for errors = 1:3
    sets = nchoosek (0:14, errors);
    for i = 1:rows (sets)
      S(end + 1, :) = syndromes (sets(i, :), a_to (2 * (0:errors - 1) + sets(i, 1)), 3, 1);
      v(end + 1, 1) = errors;
    end
  end
  [D, k] = ribm (S);
  [E, ke] = euclid_array (S);
  [om, la, used] = partial_steps (S);
  good = isequal (k, 6 - 2 * v) && all (ke >= 0) && all (used <= 6) ...
         && forney (S, D(:, 4:7), D(:, 1:3), 6, 1, 15) ...
         && forney (S, E(:, 7:-1:4), E(:, 3:-1:1), 0, 1, 15) && forney (S, la, om, 0, 1, 15);
  same ('sets of at most three positions out of 15', rows (S), 576);
  require ('the three circuits return one word for each set, t = 3', good);
  [pairs, times, regs] = stream (S, 3);
  require ('serial Euclidean array: the same pairs, one word after the other', isequal (pairs, [om, la]));
  same ('clock of the last locator symbol, first and second word', times(1:2), '16 23');
  same ('symbol registers in one serial cell', regs, 10);
  use_field (10, 1033);
  places = 36 * (0:14) + 5;
  s = syndromes (places, a_to (7 * (0:14) + 1), 15, 0);
  [d, k, seen] = ribm (s);
  require ('RS(544,514), 15 errors: the array returns the word', k == 0 && forney (s, d(16:31), d(1:15), 30, 0, 544));
  same ('clocks used', columns (seen), 30);
  s = syndromes ([places, 543], a_to (7 * (0:15) + 1), 15, 0);
  [d, k] = ribm (s);
  hits = 0;
  for p = 0:543
    hits += value (d(16:31), a_to (-p)) == 0;
  end
  same ('16 errors: k at the end, and zeros of the locator among 544', [k, hits], '0 1');
end

function scalar_and_inverse ()
  section ('The scalar and the inverse');
  use_field (8, 285);
  x = a_to (77);
  a2 = mul (mul (x, x), x);
  a3 = mul (mul (a2, a2), x);
  cube = mul (a3, a3);
  a6 = mul (cube, cube);
  a6 = mul (mul (a6, a6), a3);
  last = mul (mul (a6, a6), x);
  require ('four products in series give the inverse of a byte', mul (last, last) == inv_of (x));
end

function hardware ()
  section ('Hardware for t = 2, 4, 8 and 15');
  want = {'9 5 13 6 14 7 15 4', '15 9 23 12 26 13 27 8', '27 17 43 24 50 25 51 16', '48 31 78 45 92 46 93 30'};
  i = 0;
  for t = [2, 4, 8, 15]
    i++;
    same (sprintf ('t = %d: multipliers, adders, registers, clocks', t), ...
          [3 * t + 3, 2 * t + 1, 5 * t + 3, 3 * t, 2 * (3 * t + 1), 3 * t + 1, 2 * (3 * t + 1) + 1, 2 * t], want{i});
  end
  same ('with an inverter, t = 8: multipliers, adders, registers, clocks', [2 * 8 + 3, 2 * 8 + 1, 5 * 8 + 3, 3 * 8], '19 17 43 24');
  same ('adders in the tree path for t = 2, 8, 15', [levels(3), levels(9), levels(16)], '2 4 4');
  same ('serial Euclidean array, t = 8: multipliers, adders, registers', [4 * 16, 2 * 16, 10 * 16], '64 32 160');
  same ('its latency and the clocks between two words', [5 * 8 + 1, 2 * 8 + 1], '41 17');
  gates = 64 + 77;
  same ('gates of one byte multiplier', gates, 141);
  small = 27 * gates + 17 * 8;
  large = 50 * gates + 25 * 8;
  same ('gates for t = 8: tree design, regular array', [small, large], '3943 7250');
  same ('ratio of the gates', sprintf ('%.2f', large / small), '1.84');
  p = [2 * 1, 2 * 6 + 1 + levels(9), 1, 6 + 1];
  same ('path for t = 8: AND and XOR delays, tree then array', p, '2 17 1 7');
  same ('clocks times path', [24 * p(1), 24 * p(2), 16 * p(3), 16 * p(4)], '48 408 16 112');
  same ('ratio with equal gate delays', sprintf ('%.2f', (48 + 408) / (16 + 112)), '3.56');
end

function budgets ()
  section ('Budgets');
  same ('one RS(544,514) word at 32 symbols a clock', 544 / 32, 17);
  same ('arrays for one stream, and for two streams that share', [ceil(30 / 17), ceil(60 / 17)], '2 4');
  same ('cells and multipliers of the four arrays', [4 * 46, 4 * 92], '184 368');
  same ('30 clocks at 664.0625 MHz in ns', sprintf ('%.1f', 30 / 0.6640625), '45.2');
  use_field (8, 285);
  s = syndromes (11 * (0:7) + 2, a_to (5 * (0:7) + 3), 8, 1);
  d = ribm (s);
  cells = [25, 5, 2];
  want = [16, 80, 208];
  for i = 1:3
    [e, clocks] = folded (s, cells(i));
    same (sprintf ('t = 8 on %d cells: clocks', cells(i)), clocks, want(i));
    require ('the same registers at the end', isequal (d, e));
  end
  same ('share of 255 clocks used by one full array', sprintf ('%.1f', 100 * 16 / 255), '6.3');
  same ('clocks with one cell', 25 * 16, 400);
  same ('t = 16: cells, clocks on 7 and on 6 of them', [3 * 16 + 1, 32 * ceil(49 / 7), 32 * ceil(49 / 6)], '49 224 288');
  n = [15, 31, 255];
  r = [6, 16, 32];
  same ('serial Euclidean cells for (15,9), (31,15), (255,223)', ceil (r .* r ./ n), '3 9 5');
end

function exercises ()
  section ('Exercises');
  use_field (4, 19);
  s = syndromes (4, a_to (2), 2, 1);
  same ('one error: syndromes', names (s), '6 10 14 3');
  [c, L, ~, seen] = ibm (s, 3);
  same ('one error: discrepancies', names (seen), '6 3 zero zero');
  same ('one error: register and length', sprintf ('%s %d', names (c), L), '3 7 zero 1');
  [d, k] = ribm (s);
  same ('one error: array and k', sprintf ('%s %d', names (d), k), '10 zero 3 7 zero zero zero 2');
  [d, k] = ribm (a_to ([0, 2, 6, 10]));
  same ('three errors: array and k', sprintf ('%s %d', names (d), k), '11 zero 12 1 zero zero zero 0');
  s = syndromes ([3, 10], a_to ([5, 9]), 2, 1);
  c = ibm (s, 3);
  om = product (a_to ([0, 12, 13]), s)(1:2);
  wrong = zeros (1, 2);
  roots = [12, 5];
  for i = 1:2
    wrong(i) = mul (value (om, a_to (roots(i))), inv_of (slope (c, a_to (roots(i)))));
  end
  same ('values when only the locator carries the factor', names (wrong), '4 8');
end

use_field (4, 19);
two_errors ();
every_word ();
longer_codes ();
scalar_and_inverse ();
hardware ();
budgets ();
exercises ();
printf ('\nAll chapter 67 numbers reproduced.\n');
