% Reproduce the numbers in chapter 65 of Error Correction Coding,
% "Transform and Interpolation Decoding", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch65_transform_and_interpolation_decoding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch65_transform_and_interpolation_decoding.py and
% prints the same lines, which tools/compare-routes.sh checks. Field elements of
% GF(16) are printed as exponents of alpha, with "zero" for the element 0. A
% polynomial is a row with the constant term first and no leading zero, so the zero
% polynomial is an empty row, and a pair (N, E) is a cell array. A failure to decode
% is the text "failure". Whole rows are multiplied at once, and every product in a
% row is counted, so the counts are those of the Python route.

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

% The field in use. ex(i + 1) is alpha^i and lg(v + 1) is the exponent of v.

function use_field (q, modulus = 0)
  global Q BINARY EX LG PRODUCTS INVERSIONS
  Q = q;
  BINARY = modulus > 0;
  PRODUCTS = 0;
  INVERSIONS = 0;
  EX = zeros (1, q - 1);
  LG = zeros (1, q);
  if (BINARY)
    x = 1;
    for i = 0:q - 2
      EX(i + 1) = x;
      LG(x + 1) = i;
      x = 2 * x;
      if (x >= q)
        x = bitxor (x, modulus);
      end
    end
  end
end

function r = add (a, b)
  global Q BINARY
  if (BINARY)
    r = bitxor (a, b);
  else
    r = mod (a + b, Q);
  end
end

function r = sub (a, b)
  global Q BINARY
  if (BINARY)
    r = bitxor (a, b);
  else
    r = mod (a - b, Q);
  end
end

function r = mul (a, b)
  global Q BINARY EX LG PRODUCTS
  PRODUCTS += max (numel (a), numel (b)) * (! isempty (a) && ! isempty (b));
  if (isempty (a) || isempty (b))
    r = [];
  elseif (BINARY)
    r = EX(mod (LG(a + 1) + LG(b + 1), Q - 1) + 1) .* (a != 0) .* (b != 0);
  else
    r = mod (a .* b, Q);
  end
end

function r = inv_of (a)
  global Q BINARY EX LG INVERSIONS
  INVERSIONS += 1;
  if (BINARY)
    r = EX(mod (-LG(a + 1), Q - 1) + 1);
  else
    r = find (mod (a * (1:Q - 1), Q) == 1);
  end
end

function r = power_of (a, e)
  % A power of a nonzero element. Used for constants, so it is not counted.
  global Q BINARY EX LG
  e = mod (e, Q - 1);
  if (BINARY)
    r = EX(mod (LG(a + 1) * e, Q - 1) + 1);
  else
    r = 1;
    for i = 1:e
      r = mod (r * a, Q);
    end
  end
end

function s = names (v)
  global LG
  words = cell (1, numel (v));
  for i = 1:numel (v)
    if (v(i) == 0)
      words{i} = 'zero';
    else
      words{i} = sprintf ('%d', LG(v(i) + 1));
    end
  end
  s = strjoin (words, ' ');
end

% Polynomials.

function p = trim (p)
  last = find (p, 1, 'last');
  if (isempty (last))
    p = [];
  else
    p = p(1:last);
  end
end

function d = deg (p)
  d = numel (p) - 1;
end

function r = value (p, x)
  if (isempty (p))
    r = 0;
    return;
  end
  r = p(end);
  for i = numel (p) - 1:-1:1
    r = add (mul (r, x), p(i));
  end
end

function r = values (p, xs)
  r = zeros (1, numel (xs));
  for i = 1:numel (xs)
    r(i) = value (p, xs(i));
  end
end

function r = minus_times (a, c, b)
  % a - c b.
  r = [a, zeros(1, numel (b) - numel (a))];
  if (! isempty (b))
    k = 1:numel (b);
    r(k) = sub (r(k), mul (c, b));
  end
  r = trim (r);
end

function r = times_root (p, a)
  % (x - a) p.
  if (isempty (p))
    r = [];
  else
    r = trim ([sub(0, mul (a, p)), 0]);
    r = [r, zeros(1, numel (p) + 1 - numel (r))];
    r = add (r, [0, p]);
  end
end

function r = times (a, b)
  if (isempty (a) || isempty (b))
    r = [];
    return;
  end
  r = zeros (1, numel (a) + numel (b) - 1);
  for i = 1:numel (a)
    k = i:i + numel (b) - 1;
    r(k) = add (r(k), mul (a(i), b));
  end
  r = trim (r);
end

function [q, r] = divide (a, b)
  places = numel (a) - numel (b) + 1;
  if (places < 1)
    q = [];
    r = trim (a);
    return;
  end
  q = zeros (1, places);
  c = inv_of (b(end));
  low = numel (b) - 1;
  for s = places:-1:1
    q(s) = mul (a(s + low), c);
    if (low > 0)
      k = s:s + low - 1;
      a(k) = sub (a(k), mul (q(s), b(1:low)));
    end
  end
  q = trim (q);
  r = trim (a(1:low));
end

function f = finish (top, bottom, n, k)
  % The quotient N/E when it passes the test of the chapter, otherwise "failure".
  f = 'failure';
  if (isempty (bottom) || 2 * deg (bottom) > n - k)
    return;
  end
  [q, r] = divide (top, bottom);
  if (isempty (r) && numel (q) <= k)
    f = [q, zeros(1, k - numel (q))];
  end
end

function [N, E, found] = linear_system (points, word, k, e)
  % A nonzero solution of N(a) = r E(a), deg E <= e, deg N <= e + k - 1.
  n = numel (points);
  width = 2 * e + k + 1;
  rows = zeros (n, width);
  for i = 1:n
    powers = ones (1, e + k);
    for j = 2:e + k
      powers(j) = mul (powers(j - 1), points(i));
    end
    rows(i, :) = [powers, sub(0, mul (word(i), powers(1:e + 1)))];
  end
  pivots = [];
  for col = 1:width
    here = numel (pivots) + 1;
    if (here > n)
      break;
    end
    at = find (rows(here:n, col), 1);
    if (isempty (at))
      continue;
    end
    at += here - 1;
    rows([here, at], :) = rows([at, here], :);
    c = inv_of (rows(here, col));
    rest = col + 1:width;
    rows(here, col) = 1;
    if (! isempty (rest))
      rows(here, rest) = mul (c, rows(here, rest));
    end
    for i = 1:n
      if (i != here && rows(i, col) != 0)
        c = rows(i, col);
        rows(i, col) = 0;
        if (! isempty (rest))
          rows(i, rest) = sub (rows(i, rest), mul (c, rows(here, rest)));
        end
      end
    end
    pivots(end + 1) = col;
  end
  free = setdiff (1:width, pivots);
  found = ! isempty (free);
  N = [];
  E = [];
  if (found)
    out = zeros (1, width);
    out(free(1)) = 1;
    for i = 1:numel (pivots)
      out(pivots(i)) = sub (0, rows(i, free(1)));
    end
    N = trim (out(1:e + k));
    E = trim (out(e + k + 1:end));
  end
end

function f = by_system (points, word, k)
  n = numel (points);
  [N, E, found] = linear_system (points, word, k, floor ((n - k) / 2));
  if (found)
    f = finish (N, E, n, k);
  else
    f = 'failure';
  end
end

function [N, E, trace] = pointwise (points, word, k)
  % The pair of smaller rank after all the points, and every step on the way.
  pairs = {1, []; [], 1};
  ranks = [0, 2 * k - 1];
  trace = {};
  for i = 1:numel (points)
    a = points(i);
    r = word(i);
    low = 1 + (ranks(1) >= ranks(2));
    high = 3 - low;
    miss = [0, 0];
    for j = 1:2
      right = 0;
      left = value (pairs{j, 1}, a);
      if (! isempty (pairs{j, 2}))
        right = mul (r, value (pairs{j, 2}, a));
      end
      miss(j) = sub (left, right);
    end
    if (miss(low) == 0)
      up = high;
    else
      up = low;
      if (miss(high) != 0)
        c = mul (miss(high), inv_of (miss(low)));
        for m = 1:2
          pairs{high, m} = minus_times (pairs{high, m}, c, pairs{low, m});
        end
      end
    end
    for m = 1:2
      pairs{up, m} = times_root (pairs{up, m}, a);
    end
    ranks(up) += 2;
    trace{end + 1} = {miss, pairs, ranks};
  end
  low = 1 + (ranks(1) >= ranks(2));
  N = pairs{low, 1};
  E = pairs{low, 2};
end

function f = by_points (points, word, k)
  [N, E] = pointwise (points, word, k);
  f = finish (N, E, numel (points), k);
end

function [P, M] = newton (points, word)
  % The interpolating polynomial by Newton's rule, and the product of the x - a_i.
  % The products M and the inverses of M(a_i) depend only on the points, so a
  % decoder stores them, and they are left out of the count.
  global PRODUCTS INVERSIONS
  P = [];
  M = 1;
  for j = 1:numel (points)
    a = points(j);
    saved = [PRODUCTS, INVERSIONS];
    c = inv_of (value (M, a));
    PRODUCTS = saved(1);
    INVERSIONS = saved(2);
    if (j == 1)
      P = word(1);
    else
      here = P(j - 1);
      for i = j - 2:-1:1
        here = add (mul (here, a), P(i));
      end
      c = mul (sub (word(j), here), c);
      P = [add(P, mul (c, M(1:j - 1))), c];
    end
    saved = PRODUCTS;
    M = times_root (M, a);
    PRODUCTS = saved;
  end
  P = trim (P);
end

function [R, u, quotients] = euclid (top, rest, n, k)
  % The first remainder with 2 deg R < n + k, its multiplier and the quotients.
  before = top;
  R = rest;
  u_before = [];
  u = 1;
  quotients = {};
  while (2 * deg (R) >= n + k)
    [q, r] = divide (before, R);
    if (isequal (u, 1))
      step = q;
    else
      step = times (q, u);
    end
    width = max (numel (step), numel (u_before));
    next = trim (sub ([u_before, zeros(1, width - numel (u_before))], [step, zeros(1, width - numel (step))]));
    before = R;
    R = r;
    u_before = u;
    u = next;
    quotients{end + 1} = q;
  end
end

function f = gao (points, word, k)
  n = numel (points);
  [P, M] = newton (points, word);
  [R, u, quotients] = euclid (M, P, n, k);
  if (! isempty (quotients))
    f = finish (R, u, n, k);
  elseif (numel (P) <= k)
    f = [P, zeros(1, k - numel (P))];
  else
    f = 'failure';
  end
end

function [L, c] = massey (s)
  % The Berlekamp-Massey algorithm of chapter 61: the length L and the register.
  c = 1;
  b = 1;
  L = 0;
  m = 1;
  b_inverse = 1;
  for n = 0:numel (s) - 1
    d = s(n + 1);
    for i = 1:min (L, numel (c) - 1)
      d = add (d, mul (c(i + 1), s(n - i + 1)));
    end
    if (d == 0)
      m += 1;
      continue;
    end
    factor = d;
    if (b_inverse != 1)
      factor = mul (d, b_inverse);
    end
    new = [c, zeros(1, numel (b) + m - numel (c))];
    new(m + 1) = sub (new(m + 1), factor);
    if (numel (b) > 1)
      k = m + 2:m + numel (b);
      new(k) = sub (new(k), mul (factor, b(2:end)));
    end
    if (2 * L <= n)
      b = c;
      L = n + 1 - L;
      m = 1;
      b_inverse = inv_of (d);
    else
      m += 1;
    end
    c = new;
  end
  c = trim (c);
end

function out = extend (known, register, total)
  out = known;
  while (numel (out) < total)
    term = 0;
    for i = 1:numel (register) - 1
      term = sub (term, mul (register(i + 1), out(end + 1 - i)));
    end
    out(end + 1) = term;
  end
end

function out = spectrum (beta, word, places)
  % The values r(beta^j). At beta^0 = 1 no product is needed.
  out = zeros (1, numel (places));
  for i = 1:numel (places)
    x = power_of (beta, places(i));
    if (x == 1)
      for v = word
        out(i) = add (out(i), v);
      end
    else
      out(i) = value (word, x);
    end
  end
end

function [f, V, register, E] = blahut (beta, word, k)
  % The transform decoder for c_i = f(beta^i), i = 0, ..., n - 1, with b = 1.
  global Q BINARY
  f = 'failure';
  E = [];
  n = numel (word);
  V = spectrum (beta, word, 1:n);
  [L, register] = massey (V(1:n - k));
  if (2 * L > n - k)
    return;
  end
  E = extend (V(1:n - k), register, n + L);
  if (! isequal (E(n + 1:end), E(1:L)))
    return;
  end
  f = zeros (1, k);
  for i = n - k:n - 1
    f(n - i) = sub (V(i + 1), E(i + 1));
  end
  if (! BINARY)
    scale = find (mod (n * (1:Q - 1), Q) == 1);
    if (scale != 1)
      f = mul (f, scale);
    end
  end
end

function out = classical (beta, word, k)
  % Syndromes, Berlekamp-Massey, search and Forney's formula with b = 1, for GF(2^m).
  out = 'failure';
  n = numel (word);
  s = spectrum (beta, word, 1:n - k);
  [L, register] = massey (s);
  if (numel (register) - 1 != L || 2 * L > n - k)
    return;
  end
  omega = s(1:L);
  for i = 1:L
    for j = 1:i - 1
      omega(i) = add (omega(i), mul (register(j + 1), s(i - j)));
    end
  end
  places = [];
  terms = register;
  steps = zeros (1, L);
  for m = 1:L
    steps(m) = power_of (beta, -m);
  end
  for i = 0:n - 1
    if (i > 0 && L > 0)
      terms(2:end) = mul (terms(2:end), steps);
    end
    total = 0;
    for v = terms
      total = add (total, v);
    end
    if (total == 0)
      places(end + 1) = i;
    end
  end
  if (numel (places) != L)
    return;
  end
  out = word;
  even = register(2:2:end);
  for i = places
    x = power_of (beta, -i);
    if (numel (even) == 1)
      slope = even;
    else
      slope = value (even, mul (x, x));
    end
    out(i + 1) = sub (out(i + 1), mul (value (omega, x), inv_of (slope)));
  end
end

function out = corrupt (word, positions, errors)
  out = word;
  for i = 1:numel (positions)
    out(positions(i) + 1) = add (out(positions(i) + 1), errors(i));
  end
end

function s = pair_text (N, E)
  if (isempty (E))
    E = 0;
  end
  s = [jn(N), ' / ', jn(E)];
end

function r = in_power_order (word)
  % A word on the points 1, ..., 6, listed at 1, 3, 9, ... modulo 7 instead.
  r = word([1, 3, 2, 6, 4, 5]);
end

function r = answer (route, points, word, k, beta)
  switch (route)
    case 1
      r = by_system (points, word, k);
    case 2
      r = by_points (points, word, k);
    case 3
      r = gao (points, word, k);
    case 4
      r = blahut (beta, word, k);
    case 5
      r = classical (beta, word, k);
    case 6
      r = spectrum (beta, word, 1 - k:0);
  end
end

function s = costs (routes, points, word, k, beta)
  % Products and inversions of each route, joined as in "210/0 196/0".
  global PRODUCTS INVERSIONS
  words = {};
  for route = routes
    before = [PRODUCTS, INVERSIONS];
    answer (route, points, word, k, beta);
    words{end + 1} = sprintf ('%d/%d', PRODUCTS - before(1), INVERSIONS - before(2));
  end
  s = strjoin (words, ' ');
end

function small_system (points, word)
  section ('One wrong value modulo 7');
  same ('codeword of 2 + 3x + x^2', values ([2, 3, 1], points), '6 5 6 2 0 0');
  [N, E] = linear_system (points, word, 3, 1);
  same ('N(x)', N, '6 4 6 1');
  same ('E(x)', E, '3 1');
  same ('E at the six points', values (E, points), '4 5 6 0 1 2');
  same ('N at the six points', values (N, points), '3 4 1 0 0 0');
  same ('N / E', by_system (points, word, 3), '2 3 1');
end

function small_points (points, word)
  section ('The points one at a time modulo 7');
  [~, ~, trace] = pointwise (points, word, 3);
  stated = {'1 1', '6 1 / 0', '6 / 1', '2 5';
            '1 1', '2 4 1 / 0', '0 6 / 1', '4 5';
            '2 5', '1 4 1 1 / 0', '2 3 1 / 1', '6 5';
            '6 4', '5 3 3 1 / 2', '6 4 6 1 / 3 1', '6 7';
            '3 0', '3 4 2 5 1 / 4 2', '6 4 6 1 / 3 1', '8 7';
            '4 0', '3 0 6 0 6 1 / 4 6 2', '6 4 6 1 / 3 1', '10 7'};
  for i = 1:6
    pairs = trace{i}{2};
    same (sprintf ('point %d, misses of the two pairs', points(i)), trace{i}{1}, stated{i, 1});
    same (sprintf ('point %d, first pair', points(i)), pair_text (pairs{1, 1}, pairs{1, 2}), stated{i, 2});
    same (sprintf ('point %d, second pair', points(i)), pair_text (pairs{2, 1}, pairs{2, 2}), stated{i, 3});
    same (sprintf ('point %d, ranks', points(i)), trace{i}{3}, stated{i, 4});
  end
end

function small_gao (points, word)
  section ('Gao''s decoder modulo 7');
  [P, M] = newton (points, word);
  same ('product of the x - a', M, '6 0 0 0 0 0 1');
  same ('interpolating polynomial', P, '6 4 3 4 1 2');
  [R, u, quotients] = euclid (M, P, 6, 3);
  same ('quotient, remainder, multiplier', [jn(quotients{end}), ' / ', jn(R), ' / ', jn(u)], '5 4 / 4 5 4 3 / 2 3');
  same ('message', gao (points, word, 3), '2 3 1');
end

function small_blahut (points, word)
  section ('The transform decoder modulo 7');
  same ('points and word in the order of powers of 3',
        [jn(in_power_order (points)), ' / ', jn(in_power_order (word))], '1 3 2 6 4 5 / 6 6 5 0 5 0');
  [f, V, register, E] = blahut (3, in_power_order (word), 3);
  same ('transform V_1, ..., V_6', V, '5 6 3 4 3 1');
  same ('register', register, '1 3');
  same ('error spectrum E_1, ..., E_7', E, '5 6 3 5 6 3 5');
  same ('message', f, '2 3 1');
end

function beyond_the_radius (points)
  section ('Two and three wrong values modulo 7');
  code = zeros (343, 6);
  for i = 0:342
    code(i + 1, :) = values (trim ([floor(i / 49), mod(floor (i / 7), 7), mod(i, 7)]), points);
  end
  two = [6, 5, 6, 5, 1, 0];
  same ('distance of 6 5 6 5 1 0 from the nearest codeword', min (sum (code != two, 2)), '2');
  [P, M] = newton (points, two);
  same ('its interpolating polynomial', P, '5 1 1 5 4 4');
  [R, u] = euclid (M, P, 6, 3);
  same ('Gao''s rows end with remainder and multiplier', [jn(R), ' / ', jn(u)], '2 6 0 1 5 / 2 5');
  [~, ~, found] = linear_system (points, two, 3, 1);
  if (found)
    shown = 'True';
  else
    shown = 'False';
  end
  same ('its linear system has a nonzero solution', shown, 'False');
  three = [6, 5, 1, 1, 5, 0];
  same ('message decoded from 6 5 1 1 5 0', by_points (points, three, 3), '4 0 2');
  same ('its codeword', values ([4, 0, 2], points), '6 5 1 1 5 6');
  counts = zeros (1, 4);
  solvable = 0;
  agree = true;
  exact = true;
  for i = 0:342
    word = [0, 0, 0, floor(i / 49), mod(floor (i / 7), 7), mod(i, 7)];
    d = min (sum (code != word, 2));
    first = by_system (points, word, 3);
    agree = agree && isequal (first, by_points (points, word, 3)) && isequal (first, gao (points, word, 3)) ...
            && isequal (first, blahut (3, in_power_order (word), 3));
    if (ischar (first))
      exact = exact && d > 1;
    else
      exact = exact && sum (values (trim (first), points) != word) <= 1;
    end
    counts(d + 1) += 1;
    [~, ~, found] = linear_system (points, word, 3, 1);
    solvable += found;
  end
  require ('four decoders agree on the 343 words that start 0 0 0', agree);
  require ('they answer with the codeword within distance 1, or fail', exact);
  same ('words 0 0 0 r r r at distance 0, 1, 2, 3 from the code', counts, '1 36 294 12');
  same ('of these, words whose system has a nonzero solution', solvable, '49');
end

function other_points (points, received)
  section ('The point 0, dimension 1 and a dropped point');
  same ('message from 2 6 5 6 5 0 3 at the points 0 to 6', gao (0:6, [2, 6, 5, 6, 5, 0, 3], 3), '2 3 1');
  word = [3, 3, 5, 3, 1];
  [P, M] = newton (0:4, word);
  [R, u] = euclid (M, P, 5, 1);
  same ('interpolating polynomial of 3 3 5 3 1 at the points 0 to 4', P, '3 5 1 0 1');
  same ('last remainder and multiplier for k = 1', [jn(R), ' / ', jn(u)], '4 4 4 / 6 6 6');
  same ('message', gao (0:4, word, 1), '3');
  same ('message with the sixth point dropped', by_points (points(1:5), received(1:5), 3), '2 3 1');
  same ('message from 0 0 0 5 0 0', gao (points, [0, 0, 0, 5, 0, 0], 3), '0 0 0');
end

function long_run ()
  global EX
  section ('Two errors in the (15,11) code over GF(16)');
  message = [1, 0, 0, EX(2), zeros(1, 7)];
  clean = values (trim (message), EX);
  word = corrupt (clean, [7, 8], [1, EX(13)]);
  same ('received word', names (word), '4 1 9 5 6 4 1 7 14 6 4 1 9 5 6');
  [N, E, steps] = pointwise (EX, word, 11);
  same ('point by point, E', names (E), '0 11 0');
  same ('point by point, N', names (N), '0 11 0 1 12 1');
  same ('point by point, ranks after 10, 11 and 15 points',
        [jn(steps{10}{3}), ' / ', jn(steps{11}{3}), ' / ', jn(steps{15}{3})], '20 21 / 22 21 / 26 25');
  [P, M] = newton (EX, word);
  same ('interpolating polynomial', names (P), '12 5 6 zero 4 4 1 6 5 11 13 2 zero 2 13');
  [R, u, quotients] = euclid (M, P, 15, 11);
  same ('Gao, quotients', [names(quotients{1}), ' / ', names(quotients{2})], '6 2 / 3 5');
  same ('Gao, last remainder', names (R), '7 3 7 8 4 8');
  same ('Gao, last multiplier', names (u), '7 3 7');
  [~, V, register, spread] = blahut (2, word, 11);
  same ('transform V_1, ..., V_15', names (V), '13 2 zero 2 13 11 5 6 1 4 4 zero 6 5 12');
  same ('register', names (register), '0 11 0');
  same ('error spectrum E_1, ..., E_17', names (spread), '13 2 zero 2 13 11 5 6 1 4 4 1 6 5 11 13 2');
  labels = {'message by the linear system', 'message by the point by point', 'message by Gao', 'message by the transform'};
  for route = 1:4
    same (labels{route}, names (answer (route, EX, word, 11, 2)), names (message));
  end
  third = corrupt (word, 2, EX(6));
  [f, ~, register, spread] = blahut (2, third, 11);
  same ('a third error at position 2, register', names (register), '0 4 7');
  same ('its E_1, E_2 and E_16, E_17', [names(spread(1:2)), ' / ', names(spread(16:17))], '5 11 / 12 2');
  same ('answers of the transform, points and Gao',
        [jn(f), ' ', jn(by_points (EX, third, 11)), ' ', jn(gao (EX, third, 11))], 'failure failure failure');
  tried = 0;
  corrected = 0;
  for i = 0:14
    for j = i:14
      if (i == j)
        bad = corrupt (clean, i, EX(i + 1));
      else
        bad = corrupt (clean, [i, j], [EX(mod (i + j, 15) + 1), EX(mod (i * j, 15) + 1)]);
      end
      tried += 1;
      corrected += isequal (by_points (EX, bad, 11), message) && isequal (gao (EX, bad, 11), message) ...
                   && isequal (blahut (2, bad, 11), message);
    end
  end
  same ('patterns of one or two errors tried, and corrected by all three', [tried, corrected], '120 120');
end

function counts ()
  global EX
  section ('Products and inversions');
  message = [1, 0, 0, EX(2), zeros(1, 7)];
  clean = values (trim (message), EX);
  positions = {[], 7, [7, 8]};
  errors = {[], 1, [1, EX(13)]};
  stated = {'1984/14 294/5 210/0 196/0 56/0 140/0', '2016/15 408/11 248/2 211/1 74/2 140/0', ...
            '2036/16 440/12 284/3 230/2 97/4 140/0'};
  for e = 0:2
    word = corrupt (clean, positions{e + 1}, errors{e + 1});
    same (sprintf ('(15,11), errors: %d. system points Gao transform syndromes read-out', e),
          costs (1:6, EX, word, 11, 2), stated{e + 1});
  end
  require ('the syndrome decoder finds the codeword', isequal (classical (2, word, 11), clean));
  use_field (256, 285);
  message = EX(1:239);
  clean = values (message, EX);
  word = corrupt (clean, 20 * (0:7) + 3, EX(1:8));
  require ('three decoders correct eight errors', isequal (by_points (EX, word, 239), message)
           && isequal (gao (EX, word, 239), message) && isequal (blahut (2, word, 239), message));
  require ('the syndrome decoder agrees', isequal (classical (2, word, 239), clean));
  same ('(255,239), errors: 8. points Gao transform syndromes read-out', costs (2:6, EX, word, 239, 2),
        '132363/255 71015/9 66620/8 6348/16 60452/0');
end

printf ('  %-66s %-16s chapter\n', 'quantity', 'computed');
use_field (7);
points = 1:6;
received = [6, 5, 6, 5, 0, 0];
small_system (points, received);
small_points (points, received);
small_gao (points, received);
small_blahut (points, received);
beyond_the_radius (points);
other_points (points, received);
use_field (16, 19);
long_run ();
counts ();
printf ('\nAll chapter 65 numbers reproduced.\n');
