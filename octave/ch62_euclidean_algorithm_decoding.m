% Reproduce the main numbers in chapter 62 of Error Correction Coding,
% "Decoding with the Euclidean Algorithm", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch62_euclidean_algorithm_decoding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch62_euclidean_algorithm_decoding.py and prints
% the same lines, which tools/compare-routes.sh checks. The field is GF(16) with
% alpha^4 = alpha + 1, and field elements are printed as exponents of alpha,
% with "zero" for the element 0. A polynomial is a row of coefficients with the
% constant term first, and the zero polynomial is an empty row.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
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

function stop (message)
  printf ('MISMATCH: %s\n', message);
  exit (1);
end

function section (title)
  printf ('\n%s\n', title);
end

function s = tuple (v)
  s = ['(', strjoin(arrayfun (@(x) sprintf ('%d', x), v, 'UniformOutput', false), ', '), ')'];
end

% The field: ex(i + 1) is alpha^i, lg(v + 1) is the exponent of v, and
% M(a + 1, b + 1) is the product of a and b.

function [ex, lg, M] = field ()
  persistent e l table;
  if (isempty (e))
    e = zeros (1, 15);
    l = zeros (1, 16);
    v = 1;
    for i = 1:15
      e(i) = v;
      l(v + 1) = i - 1;
      v = 2 * v;
      if (v > 15)
        v = bitxor (v, 19);
      end
    end
    table = zeros (16, 16);
    for a = 1:15
      for b = 1:15
        table(a + 1, b + 1) = e(mod (l(a + 1) + l(b + 1), 15) + 1);
      end
    end
  end
  ex = e;
  lg = l;
  M = table;
end

function r = mul (a, b)
  [~, ~, M] = field ();
  r = M(a + 1, b + 1);
end

function r = at (j)
  ex = field ();
  r = ex(mod (j, 15) + 1);
end

function r = inverse (a)
  [ex, lg] = field ();
  r = ex(mod (-lg(a + 1), 15) + 1);
end

function r = raised (a, e)
  [ex, lg] = field ();
  if (a == 0)
    r = 0;
  else
    r = ex(mod (lg(a + 1) * e, 15) + 1);
  end
end

function s = names (v)
  [~, lg] = field ();
  c = cell (1, numel (v));
  for i = 1:numel (v)
    if (v(i) == 0)
      c{i} = 'zero';
    else
      c{i} = sprintf ('%d', lg(v(i) + 1));
    end
  end
  s = strjoin (c, ' ');
end

function s = named (v, empty)
  s = names (v);
  if (isempty (s))
    s = empty;
  end
end

function s = listed (v)
  if (isempty (v))
    s = 'none';
  else
    s = jn (v);
  end
end

function s = spectrum (errors, count)
  s = zeros (1, count);
  for j = 1:count
    for e = 1:rows (errors)
      s(j) = bitxor (s(j), mul (errors(e, 2), at (errors(e, 1) * j)));
    end
  end
end

function s = binary (positions, count)
  s = spectrum ([positions(:), ones(numel (positions), 1)], count);
end

function p = locator (positions)
  p = 1;
  for i = positions(:)'
    p = bitxor ([p, 0], [0, scaled(p, at (i))]);
  end
end

function out = places (poly)
  out = [];
  for i = 0:14
    v = 0;
    for k = 1:numel (poly)
      v = bitxor (v, mul (poly(k), at (-i * (k - 1))));
    end
    if (v == 0)
      out(end + 1) = i;
    end
  end
end

function c = elimination_cost (m)
  c = (m - 1) * m * (2 * m - 1) / 6 + m * (m - 1) + m * (m + 1) / 2;
end

% Polynomials.

function p = trim (p)
  last = find (p, 1, 'last');
  if (isempty (last))
    p = zeros (1, 0);
  else
    p = p(1:last);
  end
end

function d = deg (p)
  d = numel (trim (p)) - 1;
end

function out = plus_ (a, b)
  n = max (numel (a), numel (b));
  out = trim (bitxor ([a, zeros(1, n - numel (a))], [b, zeros(1, n - numel (b))]));
end

function out = times_ (a, b)
  out = zeros (1, numel (a) + numel (b));
  for i = 1:numel (a)
    k = i:(i + numel (b) - 1);
    out(k) = bitxor (out(k), scaled (b, a(i)));
  end
  out = trim (out);
end

function out = scaled (p, c)
  [~, ~, M] = field ();
  out = reshape (M(c + 1, p + 1), 1, numel (p));
end

function [q, r, tally] = divide (f, g, tally)
  g = trim (g);
  b = numel (g) - 1;
  e = numel (f) - 1 - b;
  lead = inverse (g(end));
  tally(2) += 1;
  q = zeros (1, e + 1);
  for k = e:-1:0
    q(k + 1) = mul (f(k + b + 1), lead);
    tally(1) += 1 + b;
    j = (k + 1):(k + b + 1);
    f(j) = bitxor (f(j), scaled (g, q(k + 1)));
  end
  r = trim (f);
end

% The algorithm. The rows are numbered -1, 0, 1, ..., so row i of the chapter
% is t(i + 2) here, with quotient q, remainder r and multipliers u and w.

function [t, tally] = euclid (s, limit)
  if (nargin < 2)
    limit = numel (s) / 2;
  end
  tally = [0 0];
  none = zeros (1, 0);
  t = struct ('q', {none, none}, 'r', {[zeros(1, numel (s)), 1], trim(s)}, 'u', {none, 1}, 'w', {1, none});
  while (deg (t(end).r) >= limit)
    a = t(end - 1);
    b = t(end);
    [q, r, tally] = divide (a.r, b.r, tally);
    if (numel (t) == 2)
      tally(1) -= 1;
    else
      tally(1) += numel (q) * numel (b.u);
    end
    t(end + 1) = struct ('q', q, 'r', r, 'u', plus_ (a.u, times_ (q, b.u)), 'w', plus_ (a.w, times_ (q, b.w)));
  end
end

function [u, r, tally] = solve (s)
  [t, tally] = euclid (s);
  u = t(end).u;
  r = t(end).r;
  if (u(1) == 0)
    u = r = [];
  elseif (deg (u) > 0)
    c = inverse (u(1));
    tally(2) += 1;
    tally(1) += deg (u) + numel (r);
    u = scaled (u, c);
    r = scaled (r, c);
  end
end

function t = cost (s)
  [~, ~, t] = solve (s);
end

function k = outcome (s)
  t = euclid (s);
  u = t(end).u;
  if (u(1) == 0)
    k = 'constant';
  elseif (deg (t(end).r) >= deg (u))
    k = 'degree';
  elseif (numel (places (u)) == deg (u))
    k = 'pass';
  else
    k = 'roots';
  end
end

% The Berlekamp-Massey algorithm of chapter 61.

function [len, polys] = synthesize (s)
  [~, ~, M] = field ();
  len = zeros (1, numel (s));
  polys = cell (1, numel (s));
  c = b = b_inverse = 1;
  L = Lb = 0;
  m = -1;
  for n = 0:(numel (s) - 1)
    v = 0;
    for i = 0:L
      v = bitxor (v, M(c(i + 1) + 1, s(n - i + 1) + 1));
    end
    if (v != 0)
      f = M(v + 1, b_inverse + 1);
      changed = (2 * L <= n);
      new_length = L;
      if (changed)
        new_length = n + 1 - L;
      end
      new = [c, zeros(1, new_length - L)];
      for i = 0:Lb
        new(n - m + i + 1) = bitxor (new(n - m + i + 1), M(f + 1, b(i + 1) + 1));
      end
      if (changed)
        b = c;
        Lb = L;
        b_inverse = inverse (v);
        m = n;
      end
      c = new;
      L = new_length;
    end
    len(n + 1) = L;
    polys{n + 1} = c;
  end
end

function [L, p] = register (s)
  L = 0;
  p = 1;
  if (! isempty (s))
    [len, polys] = synthesize (s);
    L = len(end);
    p = trim (polys{end});
  end
end

function out = binary_word_syndromes ()
  out = zeros (1024, 6);
  k = 0;
  for a = 0:15
    for b = 0:15
      for c = [0, 1, at(5), at(10)]
        k += 1;
        out(k, :) = [a, raised(a, 2), b, raised(a, 4), c, raised(b, 2)];
      end
    end
  end
end

% One of each 15 scaled sequences of four symbols, and the zero sequence first.

function [out, weight] = symbol_sequences ()
  all_of = zeros (16 ^ 4, 4);
  v = (0:(16 ^ 4 - 1))';
  for k = 4:-1:1
    all_of(:, k) = mod (v, 16);
    v = floor (v / 16);
  end
  keep = false (rows (all_of), 1);
  for r = 1:rows (all_of)
    f = find (all_of(r, :), 1);
    keep(r) = isempty (f) || all_of(r, f) == 1;
  end
  out = all_of(keep, :);
  weight = [1, 15 * ones(1, rows (out) - 1)];
end

function s = regular (t)
  for k = 1:1999
    state = k;
    s = zeros (1, 2 * t);
    for i = 1:(2 * t)
      state = mod (1103 * state + 377, 65537);
      s(i) = mod (state, 16);
    end
    x = euclid (s);
    if (numel (x) == t + 2 && all (arrayfun (@(y) numel (y.q), x(3:end)) == 2) && x(end).u(1) != 0 ...
        && numel (x(end).r) == t)
      return;
    end
  end
  stop ('no regular sequence found');
end

function show (s, stated)
  t = euclid (s);
  if (numel (t) - 1 != numel (stated))
    stop ('the number of rows differs');
  end
  for i = 1:numel (stated)
    x = t(i + 1);
    same (sprintf ('row %d: quotient | remainder | multiplier', i - 1), ...
          [named(x.q, '-'), ' | ', named(x.r, '0'), ' | ', names(x.u)], stated{i});
  end
end

function s = both (s)
  [u, r] = solve (s);
  s = [names(u), ' | ', names(r)];
end

function check (s)
  t = numel (s) / 2;
  x = euclid (s, 0);
  stops = 0;
  for i = 1:numel (x)
    if (! isequal (plus_ (times_ (x(i).u, trim (s)), times_ (x(i).w, x(1).r)), trim (x(i).r)))
      stop ('the invariant fails');
    end
    if (i > 1)
      if (deg (x(i).u) + deg (x(i - 1).r) != 2 * t)
        stop ('the degree relation fails');
      end
      if (! isequal (plus_ (times_ (x(i).u, x(i - 1).w), times_ (x(i - 1).u, x(i).w)), 1))
        stop ('the cross product fails');
      end
      stops += deg (x(i).u) <= t && deg (x(i).r) < t;
    end
  end
  if (stops != 1)
    stop ('the stopping step is not single');
  end
end

function seen = backward (s)
  t = numel (s) / 2;
  x = euclid (s);
  turned = fliplr (s);
  seen = 0;
  for i = 2:(numel (x) - 1)
    d = deg (x(i).u);
    n = d + deg (x(i + 1).u) - 1;
    flipped = trim (scaled (fliplr (x(i).u), inverse (x(i).u(end))));
    [L, p] = register (turned(1:n));
    if (deg (x(i).r) < t || L != d || ! isequal (p, flipped))
      stop ('a multiplier is not the register of the reversed syndromes');
    end
    seen += 1;
  end
end

function agree (s)
  [L, p] = register (s);
  [u, r] = solve (s);
  if (! isempty (u) != (L <= numel (s) / 2))
    stop ('the constant term and the length disagree');
  end
  if (! isempty (u) && (! isequal (trim (u), p) || max (deg (u), deg (r) + 1) != L))
    stop ('the two algorithms disagree');
  end
end

function v = counts (kinds, weight)
  names_of = {'pass', 'constant', 'degree', 'roots'};
  v = cellfun (@(k) sum (weight(strcmp (kinds, k))), names_of);
end

function out = over (f, table)
  out = arrayfun (@(k) f (table(k, :)), 1:rows (table), 'UniformOutput', false);
end

three = [1 6 13];
two = [4 10];
one = 5;
symbol_errors = [3, at(5); 10, at(9)];
words = binary_word_syndromes ();
[symbols, weight] = symbol_sequences ();

printf ('  %-66s %-16s chapter\n', 'quantity', 'computed');

section ('Dividing x^6 by the syndrome polynomial, errors at 1, 6 and 13');
s = binary (three, 6);
same ('S_1 to S_6', names (s), '4 8 9 1 0 3');
same ('inverse of the leading coefficient', names (inverse (s(6))), '12');
same ('alpha^12 x times S(x), from x to x^6', names (scaled (s, at (12))), '1 5 6 13 12 0');
same ('alpha^9 times S(x)', names (scaled (s, at (9))), '13 2 3 10 9 12');
show (s, {'- | 4 8 9 1 0 3 | 0', '9 12 | 13 5 11 7 10 | 9 12', 'zero 8 | 4 14 10 0 | 0 2 5', ...
          '13 10 | 14 zero 0 | 10 14 10 0'});
x = euclid (s);
same ('degrees of the remainders, from x^6', arrayfun (@(y) deg (y.r), x), '6 5 4 3 2');
same ('degrees of the multipliers, from u_0', arrayfun (@(y) deg (y.u), x(2:end)), '0 1 2 3');
same ('inverse of the constant term', names (inverse (x(end).u(1))), '5');
[u, r] = solve (s);
same ('scaled multiplier, the locator polynomial', names (u), '0 4 0 5');
same ('scaled remainder, the evaluator polynomial', names (r), '4 zero 5');
require ('the multiplier is the product over the three errors', isequal (u, locator (three)));
same ('positions of the roots', listed (places (u)), '1 6 13');
same ('the other multiplier w_3', names (x(end).w), '0 6 3');

section ('One division too many');
x = euclid (s, 0);
same ('u_4', names (x(6).u), '10 14 14 zero 0');
same ('r_4', names (x(6).r), '14');
same ('degrees of u_4 and u_5', arrayfun (@(y) deg (y.u), x(6:end)), '4 6');
same ('r_5', named (x(7).r, '0'), '0');

section ('The identities behind the method, over every syndrome');
for k = 1:rows (words)
  check (words(k, :));
  agree (words(k, :));
end
for k = 1:rows (symbols)
  check (symbols(k, :));
  agree (symbols(k, :));
end
same ('sequences for the (15,5) code', rows (words), 1024);
same ('sequences for the symbol code', sum (weight), 65536);
require ('invariant, degree relation, cross product, one stopping step', true);
require ('scaled result equals the Berlekamp-Massey register, or both exceed t', true);
same ('multipliers before the stop, (15,5) code', sum (cell2mat (over (@backward, words))), 2808);
same ('multipliers before the stop, symbol code', sum (weight .* cell2mat (over (@backward, symbols))), 122880);
require ('each is the register of the syndromes read backwards', true);

section ('The outcome of the three tests');
same ('(15,5) code: pass, constant, degree, roots', counts (over (@outcome, words), ones (1, 1024)), '576 48 0 400');
v = counts (over (@outcome, symbols), weight);
same ('symbol code: pass, constant, degree, roots', v, '23851 3855 3630 34200');
same ('symbol code: failures in all', 65536 - v(1), 41685);
same ('symbol code: patterns of at most two errors', 1 + 15 * 15 + 105 * 225, 23851);
same ('binary code: patterns of at most three errors', 1 + 15 + 105 + 455, 576);
runs = cell2mat (over (@(y) numel (euclid (y)) - 2, words));
same ('(15,5) code: runs with 0, 1, 2 and 3 divisions', arrayfun (@(k) sum (runs == k), 0:3), '1 48 165 810');

section ('Beside the Berlekamp-Massey algorithm');
s = binary (three, 6);
[~, polys] = synthesize (s);
same ('register after S_1, S_2', names (trim (polys{2})), '0 4');
same ('register after S_1 to S_4', names (trim (polys{4})), '0 4 4');
same ('register after S_1 to S_6', names (trim (polys{6})), '0 4 0 5');
x = euclid (s);
same ('u_1 with constant term 1', names (scaled (x(3).u, inverse (x(3).u(1)))), '0 3');
same ('u_2 with constant term 1', names (scaled (x(4).u, inverse (x(4).u(1)))), '0 2 5');
turned = fliplr (s);
same ('the syndromes backwards', names (turned), '3 0 1 9 8 4');
[~, polys] = synthesize (turned);
stated = {'0 12', '0 12 10', '0 10 14 10'};
for k = 1:3
  u = x(k + 2).u;
  same (sprintf ('backwards, register after %d symbols', 2 * k), names (trim (polys{2 * k})), stated{k});
  same (sprintf ('u_%d read backwards over its leading coefficient', k), ...
        names (scaled (fliplr (u), inverse (u(end)))), stated{k});
end

section ('A run over symbols of four bits, alpha^5 at 3 and alpha^9 at 10');
s = spectrum (symbol_errors, 4);
show (s, {'- | 5 10 4 10 | 0', '14 5 | 4 13 14 | 14 5', '0 11 | 8 7 | 3 0 1'});
[u, r] = solve (s);
same ('inverse of the constant term', names (inverse (at (3))), '12');
same ('locator polynomial', names (u), '0 12 13');
same ('evaluator polynomial', names (r), '5 4');
same ('positions of the roots', listed (places (u)), '3 10');
same ('multiplications and inversions', tuple (cost (s)), '(21, 3)');

section ('Counting operations');
same ('three errors: multiplications and inversions', tuple (cost (binary (three, 6))), '(45, 4)');
for t = 1:16
  if (! isequal (cost (regular (t)), [4 * t * t + 4 * t - 3, t + 1]))
    stop (sprintf ('the count for the regular case fails at t = %d', t));
  end
end
require ('regular case for t = 1 to 16: 4t^2 + 4t - 3 and t + 1', true);
sizes = [2 3 4 8 9 16];
stated = {'21 9 10 7', '45 19 22 20', '77 33 39 42', '285 129 157 260', '357 163 199 357', '1085 513 633 1736'};
for k = 1:6
  t = sizes(k);
  omega = t * (t - 1) / 2;
  same (sprintf ('t = %d: Euclid, BM, BM with evaluator, elimination with it', t), ...
        [4 * t * t + 4 * t - 3, 2 * t * t + 1, 2 * t * t + 1 + omega, elimination_cost(t) + omega], stated{k});
end
v = sortrows (cell2mat (over (@cost, words)'));
same ('largest count over the 1024 values', tuple (v(end, :)), '(45, 4)');
v = sortrows (cell2mat (over (@cost, symbols)'));
same ('largest count over the symbol sequences', tuple (v(end, :)), '(21, 3)');

section ('Worked examples');
s = binary ([0 5 10], 6);
same ('errors at 0, 5 and 10', names (s), 'zero zero 0 zero zero 0');
show (s, {'- | zero zero 0 zero zero 0 | 0', 'zero 0 | zero zero zero 0 | zero 0', ...
          'zero zero 0 | zero zero 0 | 0 zero zero 0'});
s = spectrum ([6, at(2)], 4);
same ('one error of value alpha^2 at 6', names (s), '8 14 5 11');
show (s, {'- | 8 14 5 11 | 0', '13 4 | 6 | 13 4'});
same ('locator and evaluator', both (s), '0 6 | 8');
s = binary (0:3, 6);
same ('errors at 0, 1, 2 and 3', names (s), '12 9 12 3 0 9');
x = euclid (s);
same ('last multiplier and remainder', [names(x(end).u), ' | ', names(x(end).r)], '5 2 14 2 | 2 zero 2');
same ('scaled multiplier', names (solve (s)), '0 12 9 12');
same ('roots', listed (places (x(end).u)), 'none');
s = [0 0 0 0 1 0];
show (s, {'- | zero zero zero zero 0 | 0', 'zero zero 0 | 0 | zero zero 0'});
same ('outcome', outcome (s), 'constant');
s = spectrum ([0, 1; 1, at(2); 2, at(1)], 4);
same ('three errors in the symbol code', names (s), '0 2 6 10');
show (s, {'- | 0 2 6 10 | 0', '1 5 | 1 11 | 1 5'});
same ('outcome', outcome (s), 'degree');
same ('position of the root', listed (places (euclid (s)(end).u)), '4');

section ('Exercises');
s = binary (two, 6);
same ('errors at 4 and 10', names (s), '2 4 11 8 zero 7');
show (s, {'- | 2 4 11 8 zero 7 | 0', 'zero 8 | zero 10 12 4 1 | zero 8', '9 6 | 2 | 0 2 14'});
s = binary (one, 6);
same ('one error at 5', names (s), '5 10 0 5 10 0');
show (s, {'- | 5 10 0 5 10 0 | 0', '10 0 | 0 | 10 0'});
same ('locator and evaluator', both (s), '0 5 | 5');
s = binary ([3 8 10], 6);
same ('errors at 3, 8 and 10', names (s), '9 3 0 6 zero 0');
show (s, {'- | 9 3 0 6 zero 0 | 0', 'zero 0 | zero 9 3 0 6 | zero 0', '3 9 | 9 10 8 7 | 0 3 9', ...
          '2 14 | 11 zero 8 | 2 11 9 8'});
same ('locator and evaluator', both (s), '0 9 7 6 | 9 zero 6');
same ('syndromes 0, 1, 0, 0', outcome ([0 1 0 0]), 'degree');
same ('syndromes 0, 0, 1, 0', outcome ([0 0 1 0]), 'constant');
s = binary ([0 1 2 4], 6);
same ('errors at 0, 1, 2 and 4', names (s), '2 4 9 8 5 3');
x = euclid (s);
same ('last multiplier', names (x(end).u), '3 5 5 11');
same ('scaled multiplier', names (solve (s)), '0 2 2 8');
same ('positions of the roots', listed (places (solve (s))), '5 8 10');
same ('t = 4: Euclid, BM with evaluator', [4 * 16 + 16 - 3, 2 * 16 + 1 + 6], '77 39');

printf ('\nAll chapter 62 numbers reproduced.\n');
