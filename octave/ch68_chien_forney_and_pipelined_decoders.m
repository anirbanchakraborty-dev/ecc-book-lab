% Reproduce the numbers in chapter 68 of Error Correction Coding,
% "Chien, Forney, and Pipelined Decoders", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch68_chien_forney_and_pipelined_decoders.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch68_chien_forney_and_pipelined_decoders.py and prints the
% same lines, which tools/compare-routes.sh checks. The solver and the search treat a
% whole table of words at once, one word to a row, and the clocked decoder keeps one
% variable for every register of the model.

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

% ------------------------------------------------------------------ the field

function use_field (m, modulus)
  % EX(i + 1) is alpha^i and LG(v + 1) is the exponent of v
  global M Q EX LG
  M = m;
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

function r = ratio (a, b)
  % a / b, and 0 where b is 0
  global LG
  r = mul (a, a_to (-reshape (LG(b + 1), size (b)))) .* (b != 0);
end

function r = xorsum (A)
  % the sum of every row
  r = zeros (rows (A), 1);
  for i = 1:columns (A)
    r = bitxor (r, A(:, i));
  end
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

function w = ones_of (c)
  % the number of ones in each row of the matrix of multiplication by c
  global M
  columns_ = mul (c * ones (1, M), 2 .^ (0:M - 1));
  w = zeros (1, M);
  for b = 0:M - 1
    w(b + 1) = sum (bitand (floor (columns_ / 2 ^ b), 1));
  end
end

function g = cost (exponents_)
  % XOR gates of the multipliers by these powers of alpha, nothing shared
  global Q
  g = 0;
  for e = mod (exponents_(:)', Q - 1)
    g += sum (ones_of (a_to (e)) - 1);
  end
end

function n = levels (signals)
  n = 0;
  while (2 ^ n < signals)
    n++;
  end
end

function d = degrees (A)
  d = -ones (rows (A), 1);
  for i = 1:columns (A)
    d(A(:, i) != 0) = i - 1;
  end
end

function S = syndromes (Y, t, b)
  % one received word to a row, the symbol at position 0 first
  S = zeros (rows (Y), 2 * t);
  for j = 0:2 * t - 1
    S(:, j + 1) = xorsum (mul (Y, a_to ((0:columns (Y) - 1) * (b + j))));
  end
end

function y = word_of (n, places, values_)
  y = zeros (1, n);
  y(places + 1) = values_;
end

% ------------------------------------------------------------------ the solver

function [D, T, G, K] = array_step (D, T, G, K, z)
  % one clock of the row of cells, for every word. An empty z means an ordinary clock
  down = [D(:, 2:end), zeros(rows (D), 1)];
  if (! isempty (z))
    D = bitxor (down, mul (z, D));
    T = D;
    G = ones (rows (D), 1);
    K = zeros (rows (D), 1);
    return;
  end
  first = D(:, 1);
  new = bitxor (mul (G, down), mul (first, T));
  change = first != 0 & K >= 0;
  T(change, :) = down(change, :);
  G(change) = first(change);
  K = ifelse_ (change, -K - 1, K + 1);
  D = new;
end

function r = ifelse_ (mask, a, b)
  r = b;
  r(mask) = a(mask);
end

function D = start (S, wide)
  r = columns (S);
  if (! wide)
    r = r / 2;
  end
  D = [S, zeros(rows (S), r), ones(rows (S), 1)];
end

function [lam, high, K, trace] = solve (S, places, wide)
  D = start (S, wide);
  steps = columns (S);
  split = steps;
  if (! wide)
    split = steps / 2;
  end
  T = D;
  G = ones (rows (S), 1);
  K = zeros (rows (S), 1);
  trace = D(1, :);
  for c = 1:steps
    z = [];
    if (c <= numel (places))
      z = a_to (places(c));
    end
    [D, T, G, K] = array_step (D, T, G, K, z);
    trace(c + 1, :) = D(1, :);
  end
  lam = D(:, split + 1:end);
  high = D(:, 1:split);
end

% ------------------------------------------------------------------ the search

function u = search_load (n, t, b, lam, high)
  u.steps = 0:columns (lam) - 1;
  u.shifts = (0:columns (high) - 1) + b + 2 * t;
  u.r = mul (lam, a_to (-u.steps * n));
  u.w = mul (high, a_to (-u.shifts * n));
end

function [odd, total, top] = search_lane (u, j)
  R = mul (u.r, a_to (u.steps * j));
  odd = xorsum (R(:, 2:2:end));
  total = bitxor (odd, xorsum (R(:, 1:2:end)));
  top = xorsum (mul (u.w, a_to (u.shifts * j)));
end

function u = search_step (u, p)
  u.r = mul (u.r, a_to (u.steps * p));
  u.w = mul (u.w, a_to (u.shifts * p));
end

function [hit, V, clocks] = find_all (n, p, t, b, lam, high)
  % hit marks the zeros at positions 0 to n - 1, V holds the values there
  u = search_load (n, t, b, lam, high);
  hit = false (rows (lam), n);
  V = zeros (rows (lam), n);
  clocks = zeros (1, n);
  for c = 0:ceil (n / p) - 1
    for j = 1:p
      i = n - c * p - j;
      if (i >= 0)
        [odd, total, top] = search_lane (u, j);
        hit(:, i + 1) = total == 0;
        V(:, i + 1) = ratio (top, odd) .* (total == 0);
        clocks(i + 1) = c;
      end
    end
    u = search_step (u, p);
  end
end

function [places, vals, at] = one_search (n, p, t, b, lam, high)
  % the zeros of one word in the order in which they are found
  [hit, V, clocks] = find_all (n, p, t, b, lam, high);
  places = fliplr (find (hit)) - 1;
  vals = V(places + 1);
  at = clocks(places + 1);
end

function count = zeros_of (n, lam)
  count = zeros (rows (lam), 1);
  for i = 0:n - 1
    count += xorsum (mul (lam, a_to (-i * (0:columns (lam) - 1)))) == 0;
  end
end

% ---------------------------------------------------------------- the decoder

function [clk, left, fin, most] = decoder (words, t, b, p, units, d, hold, fold, erased)
  % clk holds the clocks at which groups leave and left the words that left. A cell
  % array in erased gives the erased positions and selects the longer array
  n = columns (words);
  nw = rows (words);
  width = n / p;
  solving = 2 * t * fold;
  wide = iscell (erased);
  J = b + (0:2 * t - 1);
  syn = zeros (1, 2 * t);
  arrays = cell (1, units);
  pipe = {};
  memory = {};
  search = [];
  clk = [];
  most = 0;
  left = -ones (nw, n);
  pairs = zeros (nw, n);
  counts = zeros (1, nw);
  early = zeros (1, nw);
  wanted = zeros (1, nw);
  fin = zeros (1, nw);
  delay = width + solving + d + hold * width;
  c = 0;
  while (numel (clk) < width * nw)
    w = floor (c / width);
    group = mod (c, width);
    arriving = [];
    if (w < nw)
      arriving = words(w + 1, n - group * p - (0:p - 1));
    end
    entry = [];
    if (! isempty (search))
      entry = search;
      for j = 1:p
        [entry.odd(j), entry.total(j), entry.top(j)] = search_lane (search.u, j);
      end
    end
    pipe{end + 1} = entry;
    late = [];
    if (numel (pipe) > d)
      late = pipe{1};
      pipe(1) = [];
    end
    if (! isempty (late))
      at = n - late.clock * p - (1:p);
      hit = late.total == 0;
      counts(late.word) += sum (hit);
      v = ratio (late.top, late.odd);
      pairs(late.word, at(hit) + 1) = v(hit);
    end
    if (c >= delay)
      word = floor ((c - delay) / width) + 1;
      if (word <= nw)
        at = n - mod (c - delay, width) * p - (0:p - 1);
        good = early(word);
        if (hold)
          good = fin(word);
        end
        left(word, at) = bitxor (memory{1}, pairs(word, at) * good);
        memory(1) = [];
        clk(end + 1) = c;
      end
    end
    if (! isempty (late) && late.clock == width - 1)
      fin(late.word) = early(late.word) && counts(late.word) == wanted(late.word);
    end
    % the closing edge
    if (! isempty (arriving))
      memory{end + 1} = arriving;
      most = max (most, numel (memory));
    end
    if (! isempty (search))
      search.u = search_step (search.u, p);
      search.clock++;
      if (search.clock == width)
        search = [];
      end
    end
    for u = 1:units
      A = arrays{u};
      if (isempty (A))
        continue;
      end
      A.done++;
      places = [];
      if (wide)
        places = erased{A.word};
      end
      if (mod (A.done, fold) == 0)
        z = [];
        if (A.done / fold <= numel (places))
          z = a_to (places(A.done / fold));
        end
        [A.D, A.T, A.G, A.K] = array_step (A.D, A.T, A.G, A.K, z);
      end
      arrays{u} = A;
      if (A.done == solving)
        if (! isempty (search))
          error ('the search is still busy');
        end
        split = t;
        if (wide)
          split = 2 * t;
        end
        wanted(A.word) = floor ((2 * t + numel (places) - A.K) / 2);
        early(A.word) = numel (places) <= 2 * t && A.K >= 0 && degrees (A.D(split + 1:end)) == wanted(A.word);
        search.word = A.word;
        search.clock = 0;
        search.u = search_load (n, t, b, A.D(split + 1:2 * split + 1), A.D(1:split));
        arrays{u} = [];
      end
    end
    if (! isempty (arriving))
      terms = mul (arriving' * ones (1, 2 * t), a_to ((p - 1:-1:0)' * J));
      syn = bitxor (mul (syn * (group > 0), a_to (J * p)), xorsum (terms')');
      if (group == width - 1)
        u = mod (w, units) + 1;
        if (! isempty (arrays{u}))
          error ('the array is still busy');
        end
        A = [];
        A.word = w + 1;
        A.D = start (syn, wide);
        A.T = A.D;
        A.G = 1;
        A.K = 0;
        A.done = 0;
        arrays{u} = A;
      end
    end
    c++;
  end
end

function ok = leaves_as (left, word, wanted, bad)
  % whether one word differs from the wanted one exactly at the positions in bad
  ok = isequal (find (left(word, :) != wanted) - 1, bad);
end

% ------------------------------------------------------------------ the counts

function [mults, gates, load_, adders] = search_gates (n, p, terms, sums)
  global M Q
  lanes = mod (terms' * (1:p), Q - 1);
  mults = sum (lanes(:) != 0);
  gates = cost (lanes);
  load_ = cost (-terms * n);
  adders = p * sums * M;
end

function e = exponents (t, b, erasures_)
  top = t;
  if (erasures_)
    top = 2 * t;
  end
  e = [1:top, (0:top - 1) + b + 2 * t];
end

function s = whole (n, t, b, p)
  [mults, gates, load_, adders] = search_gates (n, p, exponents (t, b, false), 2 * t - 1);
  s = [mults, gates, load_, adders];
end

function n = slowest (terms)
  n = 0;
  for e = terms(:)'
    n = max (n, levels (max (ones_of (a_to (e)))));
  end
end

function cells = least_cells (t, clocks)
  cells = 1;
  while (2 * t * ceil ((3 * t + 1) / cells) > clocks)
    cells++;
  end
end

function worst = longest_wait (words, width)
  free = 0;
  worst = 0;
  for w = 1:numel (words)
    for at = (w - 1) * width + sort (words{w})
      free = max (free, at);
      worst = max (worst, free - at);
      free++;
    end
  end
end

function r = below (m)
  % x -> 16807 x mod 2^31 - 1
  global X
  X = mod (16807 * X, 2147483647);
  r = mod (X, m);
end

function y = drawn (n, count)
  global Q
  y = zeros (1, n);
  while (sum (y != 0) < count)
    i = below (n);
    v = 1 + below (Q - 1);
    if (y(i + 1) == 0)
      y(i + 1) = v;
    end
  end
end

function s = either (hold)
  s = 'releases';
  if (hold)
    s = 'waits';
  end
end

% ------------------------------------------------------------------ the checks

function by_hand ()
  section ('The word with two errors, searched clock by clock');
  use_field (4, 19);
  s = syndromes (word_of (15, [3, 10], a_to ([5, 9])), 2, 1);
  same ('syndromes', names (s), '5 10 4 10');
  [lam, high, k] = solve (s, [], false);
  same ('cells 0 and 1, the high part', names (high), '13 9');
  same ('cells 2, 3 and 4, the locator', names (lam(1:3)), '1 13 14');
  same ('the counter', k, 0);
  stated = {'1 14 1 | 3 0 | 14 14', '1 0 3 | 8 6 | 7 14', '1 1 5 | 13 12 | 5 1', ...
            '1 2 7 | 3 3 | 13 zero', '1 3 9 | 8 9 | zero 12', '1 4 11 | 13 0 | 12 6', ...
            '1 5 13 | 3 6 | 14 2', '1 6 0 | 8 12 | 12 9', '1 7 2 | 13 3 | 13 8', ...
            '1 8 4 | 3 9 | 2 1', '1 9 6 | 8 0 | 2 2', '1 10 8 | 13 6 | zero 0', ...
            '1 11 10 | 3 12 | 7 10', '1 12 12 | 8 3 | 1 13', '1 13 14 | 13 9 | 5 10'};
  u = search_load (15, 2, 1, lam(1:3), high);
  for c = 0:14
    [odd, total, top] = search_lane (u, 1);
    terms = mul (u.r, a_to (u.steps));
    tops = mul (u.w, a_to (u.shifts));
    same (sprintf ('clock %d, position %d: terms, high terms, sums', c + 1, 14 - c), ...
          sprintf ('%s | %s | %s', names (terms), names (tops), names ([total, top])), stated{c + 1});
    u = search_step (u, 1);
  end
  [places, vals] = one_search (15, 1, 2, 1, lam, high);
  same ('positions found', places, '10 3');
  same ('their values', names (vals), '9 5');
  [places, vals, at] = one_search (15, 3, 2, 1, lam, high);
  same ('three lanes: clocks of the zeros', at + 1, '2 4');
  same ('load constants for n = 10, exponents 1, 2, 5, 6', names (a_to (-10 * [1, 2, 5, 6])), '5 10 10 0');
end

function Y = up_to_two (n)
  Y = zeros (1, n);
  for i = 1:n
    more = zeros (15, n);
    more(:, i) = 1:15;
    Y = [Y; more];
  end
  [a, b] = meshgrid (1:15, 1:15);
  for i = 1:n
    for j = i + 1:n
      more = zeros (225, n);
      more(:, i) = a(:);
      more(:, j) = b(:);
      Y = [Y; more];
    end
  end
end

function small_cases ()
  section ('Every pattern of at most two errors over GF(16)');
  cases = [15, 1, 1, 23851; 15, 3, 0, 23851; 10, 4, 7, 10276];
  for c = cases'
    n = c(1);
    Y = up_to_two (n);
    [lam, high, k] = solve (syndromes (Y, 2, c(3)), [], false);
    [hit, V] = find_all (n, c(2), 2, c(3), lam(:, 1:3), high);
    same (sprintf ('patterns tried with n = %d, p = %d, b = %d', n, c(2), c(3)), rows (Y), c(4));
    require ('the search returns every pattern, and k = 2t - 2v', ...
             isequal (hit, Y != 0) && isequal (V, Y) && all (k == 4 - 2 * sum (Y != 0, 2)));
  end
  [lam, high, k] = solve (syndromes (word_of (15, 4, a_to (2)), 2, 1), [], false);
  same ('one error: locator, high part, k', ...
        sprintf ('%s | %s | %d', names (lam(1:3)), names (high), k), '3 7 zero | 10 zero | 2');
  [places, vals, at] = one_search (15, 1, 2, 1, lam, high);
  same ('one error: position, value, clock', sprintf ('%d %s %d', places, names (vals), at + 1), '4 2 11');
  [lam, high] = solve (syndromes (word_of (15, [0, 14], a_to ([6, 3])), 2, 1), [], false);
  [places, vals, at] = one_search (15, 1, 2, 1, lam, high);
  same ('errors at both ends: clocks', at + 1, '1 15');
  [lam, high, k] = solve (syndromes (word_of (15, [0, 1, 2], a_to ([0, 2, 1])), 2, 1), [], false);
  same ('a locator that lost its top coefficient, and k', sprintf ('%s | %d', names (lam(1:3)), k), '12 1 zero | 0');
end

function gate_counts ()
  section ('XOR gates of the search with the high part beside it');
  use_field (4, 19);
  for c = [1, 2, 5, 6; 1, 2, 5, 5]
    same (sprintf ('GF(16): gates of the constant alpha^%d', c(1)), cost (c(1)), c(2));
  end
  stated = {'4 13 0 12', '8 35 0 24', '11 46 0 36'};
  for p = 1:3
    same (sprintf ('t = 2, n = 15, p = %d: multipliers, gates, load, adders', p), whole (15, 2, 1, p), stated{p});
  end
  same ('t = 2, n = 10, p = 1', whole (10, 2, 1, 1), '4 13 23 12');
  same ('n = 12: load constants and their gates', ...
        sprintf ('%s | %d', names (a_to (-12 * [1, 2, 5, 6])), whole (12, 2, 1, 1)(3)), '3 6 0 3 | 11');
  same ('GF(16): gates of the constant alpha^4', cost (4), 5);
  same ('b = 0, n = 15, p = 1', whole (15, 2, 0, 1), '4 13 0 12');
  use_field (8, 285);
  widths = [1, 3, 5, 15, 17, 51];
  stated = {'16 276 120 396', '48 947 360 1307', '80 1720 600 2320', ...
            '239 5443 1800 7243', '271 6181 2040 8221', '811 19365 6120 25485'};
  for i = 1:6
    g = whole (255, 8, 0, widths(i));
    same (sprintf ('RS(255,239), p = %d: multipliers, gates, adders, total', widths(i)), ...
          [g(1), g(2), g(4), sum(g(2:4))], stated{i});
  end
  use_field (10, 1033);
  g = whole (544, 15, 0, 32);
  same ('RS(544,514), p = 32: multipliers, gates, load, adders', g, '959 35182 1215 9280');
  same ('their sum', sum (g(2:4)), 45677);
  terms = exponents (15, 0, false);
  same ('the multipliers as a chain', 31 * cost (terms) + cost (32 * terms), 17200);
  same ('XOR levels: feedback constants, all constants', [slowest(32 * terms), slowest(terms' * (1:32))], '3 4');
  same ('XOR levels of the adders for 16 terms', levels (16), 4);
  use_field (8, 285);
  widths = [1, 15];
  stated = {'32 573 248', '479 11321 3720'};
  for i = 1:2
    [mults, gates, load_, adders] = search_gates (255, widths(i), exponents (8, 0, true), 31);
    same (sprintf ('RS(255,239) with erasures, p = %d: multipliers, gates, adders', widths(i)), ...
          [mults, gates, adders], stated{i});
  end
end

function inverters ()
  section ('One inverter behind the search');
  use_field (4, 19);
  placements = {zeros(1, 0), 0, 1, 2, [0, 0], [0, 1], [0, 2], [1, 1], [1, 2], [2, 2]};
  worst = 0;
  cases = 0;
  for a = 1:10
    for b = 1:10
      for c = 1:10
        worst = max (worst, longest_wait (placements([a, b, c]), 3));
        cases++;
      end
    end
  end
  same (sprintf ('t = 2, three clocks a word, all %d cases of three words', cases), worst, 2);
  same ('fifteen zeros at the end of a word, fifteen at the next start', ...
        longest_wait ({16 * ones(1, 15), zeros(1, 15)}, 17), 28);
  [lam, high] = solve (syndromes (word_of (15, [9, 10], [1, 1]), 2, 1), [], false);
  [places, vals, at] = one_search (15, 3, 2, 1, lam, high);
  same ('errors at 9 and 10 over GF(16), p = 3: clocks', at + 1, '2 2');
end

function balance ()
  section ('Matching the stages');
  widths = [1, 3, 5, 15, 17, 51];
  stated = {'255 1 2 208', '85 1 5 80', '51 1 9 48', '17 1 25 16', '15 2 25 16', '5 4 25 16'};
  for i = 1:6
    width = 255 / widths(i);
    units = ceil (16 / width);
    cells = least_cells (8, width * units);
    same (sprintf ('RS(255,239), p = %d: clocks a word, arrays, cells, solver', widths(i)), ...
          [width, units, cells, 16 * ceil(25 / cells)], stated{i});
  end
  same ('RS(544,514), p = 32: clocks a word, arrays', [544 / 32, ceil(30 / 17)], '17 2');
end

function whole_decoder ()
  section ('The clocked decoder');
  use_field (4, 19);
  words = [zeros(1, 15); word_of(15, 4, a_to (2)); word_of(15, [3, 10], a_to ([5, 9])); ...
           word_of(15, [0, 14], a_to ([6, 3])); word_of(15, [0, 1, 2], a_to ([0, 2, 1])); word_of(15, 0, a_to (10))];
  sent = zeros (1, 15);
  widths = [1, 3, 5];
  units = [1, 1, 2];
  stated = {'20 34', '35 49'; '10 14', '15 19'; '8 10', '11 13'};
  for i = 1:3
    for hold = 0:1
      p = widths(i);
      [clk, left, fin, most] = decoder (words, 2, 1, p, units(i), 1, hold, 1, []);
      same (sprintf ('p = %d, arrays %d, %s: first and last group of a word', p, units(i), either (hold)), ...
            [clk(1), clk(15 / p)], stated{i, hold + 1});
      same ('  groups in the memory', most, clk(1));
      require ('  every group leaves one clock after the last', isequal (clk, clk(1) + (0:numel (clk) - 1)));
      good = leaves_as (left, 5, sent, [0, 1, 2]);
      for w = [1, 2, 3, 4, 6]
        good = good && isequal (left(w, :), sent);
      end
      require ('  five words are corrected, the bad one leaves as it came', good);
    end
  end
  word = word_of (10, [0, 1, 2], a_to ([0, 10, 13]));
  s = syndromes (word, 2, 1);
  [lam, high, k] = solve (s, [], false);
  same ('three errors, n = 10: syndromes', names (s), '11 9 12 2');
  same ('  locator, k', sprintf ('%s | %d', names (lam(1:3)), k), '5 7 9 | 0');
  [places, vals, at] = one_search (10, 1, 2, 1, lam, high);
  same ('  found within the word: position, value, clock', ...
        sprintf ('%d %s %d', places, names (vals), at + 1), '7 3 3');
  same ('  zeros over all fifteen positions', one_search (15, 1, 2, 1, lam, high), '12 7');
  stated = {'7', 'none'};
  for hold = 0:1
    [clk, left, fin] = decoder (word, 2, 1, 1, 1, 1, hold, 1, []);
    same (sprintf ('  symbols altered by a decoder that %s', either (hold)), find (left != word) - 1, stated{hold + 1});
    require ('  the verdict is a failure', fin(1) == 0);
  end
end

function two_codes ()
  global X
  section ('RS(255,239) and RS(544,514) in the clocked decoder');
  X = 1;
  use_field (8, 285);
  words = [drawn(255, 8); drawn(255, 0); drawn(255, 3); drawn(255, 8)];
  cases = [13, 1, 0; 13, 1, 1; 1, 1, 0; 1, 15, 0; 1, 15, 1];
  stated = {'466 720', '721 975', '274 528', '36 52', '53 69'};
  for i = 1:5
    fold = cases(i, 1);
    p = cases(i, 2);
    hold = cases(i, 3);
    [clk, left, fin, most] = decoder (words, 8, 0, p, 1, 3, hold, fold, []);
    same (sprintf ('RS(255,239), p = %d, solver %d, %s: first, last', p, 16 * fold, either (hold)), ...
          [clk(1), clk(255 / p)], stated{i});
    require ('  memory equals the first clock, and all words are corrected', most == clk(1) && ! any (left(:)));
  end
  use_field (10, 1033);
  words = [drawn(544, 15); drawn(544, 0); drawn(544, 7); drawn(544, 15); drawn(544, 1)];
  stated = {'50 66', '67 83'};
  for hold = 0:1
    [clk, left, fin, most] = decoder (words, 15, 0, 32, 2, 3, hold, 1, []);
    same (sprintf ('RS(544,514), p = 32, two arrays, %s: first, last', either (hold)), ...
          [clk(1), clk(17)], stated{hold + 1});
    require ('  memory equals the first clock, and all words are corrected', most == clk(1) && ! any (left(:)));
  end
  same ('50 clocks of 664.0625 MHz in nanoseconds', sprintf ('%.1f', 50 * 1000 / 664.0625), '75.3');
  same ('67 clocks of 664.0625 MHz in nanoseconds', sprintf ('%.1f', 67 * 1000 / 664.0625), '100.9');
  same ('bits of 50 and of 67 groups of 32 symbols', [50, 67] * 320, '16000 21440');
  same ('bits of 466 and of 721 bytes', [466, 721] * 8, '3728 5768');
end

function S = every_syndrome ()
  v = (0:65535)';
  S = [floor(v / 4096), mod(floor (v / 256), 16), mod(floor (v / 16), 16), mod(v, 16)];
end

function failures ()
  global X
  section ('When the zeros are counted');
  use_field (4, 19);
  [lam, high, k] = solve (every_syndrome (), [], false);
  open_ = k >= 0 & degrees (lam) == 2 - k / 2;
  count = zeros_of (10, lam);
  full = count == degrees (lam);
  same ('t = 2, n = 10, all syndromes: accepted', sum (open_ & full), 10276);
  same ('t = 2, n = 10, all syndromes: refused at the start', sum (! open_), 7485);
  same ('t = 2, n = 10, all syndromes: no zero', sum (open_ & ! full & count == 0), 34125);
  same ('t = 2, n = 10, all syndromes: one zero', sum (open_ & ! full & count > 0), 13650);
  X = 1;
  use_field (8, 285);
  Y = zeros (300, 255);
  for i = 1:300
    Y(i, :) = drawn (255, 12);
  end
  [lam, high, k] = solve (syndromes (Y, 8, 0), [], false);
  [hit, V] = find_all (255, 1, 8, 0, lam(:, 1:9), high);
  open_ = k >= 0 & degrees (lam) == 8 - k / 2;
  count = sum (hit, 2);
  full = open_ & count == degrees (lam);
  some = open_ & count > 0 & ! full;
  same ('300 words with 12 errors: refused at the start', sum (! open_), 3);
  same ('  no zero, some zeros but too few, accepted', [sum(open_ & count == 0), sum(some), sum(full)], '113 184 0');
  same ('  zeros found in the 184 words', sum (count(some)), 302);
  same ('  right symbols that an early release would alter', sum (sum (V(some, :) != 0 & Y(some, :) == 0)), 286);
end

function erasures ()
  section ('Erasures');
  use_field (4, 19);
  y = word_of (15, [3, 6, 10], a_to ([5, 2, 9]));
  [lam, high, k, trace] = solve (syndromes (y, 2, 1), [6, 10], true);
  stated = {'4 11 8 14 zero zero zero zero 0', '14 0 zero 5 zero zero zero 0 6', ...
            '7 10 5 0 zero zero 0 7 1', '11 1 11 7 zero 0 zero 7 8', '14 9 10 zero 7 11 0 11 zero'};
  for c = 1:5
    same (sprintf ('cells after clock %d', c - 1), names (trace(c, :)), stated{c});
  end
  same ('k at the end', k, 0);
  [places, vals] = one_search (15, 1, 2, 1, lam, high);
  same ('positions', places, '10 6 3');
  same ('values', names (vals), '9 2 5');
  marks = [6, 10, 0, 14];
  stated = [23851, 3376, 50176, 4096, 65536];
  S = every_syndrome ();
  for e = 0:4
    [lam, high, k] = solve (S, marks(1:e), true);
    need = (4 + e - k) / 2;
    ok = k >= 0 & degrees (lam) == need & zeros_of (15, lam) == need;
    same (sprintf ('%d erasures: syndrome sets accepted', e), sum (ok), stated(e + 1));
    if (e == 1 || e == 3)
      [hit, V] = find_all (15, 1, 2, 1, lam(ok, :), high(ok, :));
      require ('  the values reproduce the syndromes, erased places included', ...
               isequal (syndromes (V, 2, 1), S(ok, :)) && all (all (hit(:, marks(1:e) + 1))));
    end
  end
  lists = {[6, 10], [], [0, 14, 7, 2], 5, [1, 2, 3, 4, 5], 8};
  words = [y; word_of(15, [3, 10], a_to ([5, 9])); word_of(15, [0, 7, 2], [1, a_to([4, 8])]); ...
           word_of(15, [5, 12], [1, a_to(7)]); word_of(15, 1, 1); zeros(1, 15)];
  stated = {'20 34', '35 49'};
  for hold = 0:1
    [clk, left] = decoder (words, 2, 1, 1, 1, 1, hold, 1, lists);
    same (sprintf ('with erasures, %s: first and last group', either (hold)), [clk(1), clk(15)], stated{hold + 1});
    good = leaves_as (left, 5, zeros (1, 15), 1);
    for w = [1, 2, 3, 4, 6]
      good = good && ! any (left(w, :));
    end
    require ('  five words are corrected, five erasures are refused', good);
  end
  same ('t = 8: cells and multipliers without and with erasures', ...
        [3 * 8 + 1, 6 * 8 + 2, 4 * 8 + 1, 8 * 8 + 2], '25 50 33 66');
end

by_hand ();
small_cases ();
gate_counts ();
inverters ();
balance ();
whole_decoder ();
two_codes ();
failures ();
erasures ();
printf ('\nAll chapter 68 numbers reproduced.\n');
