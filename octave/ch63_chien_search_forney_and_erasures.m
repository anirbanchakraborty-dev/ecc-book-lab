% Reproduce the main numbers in chapter 63 of Error Correction Coding,
% "The Chien Search, Forney's Formula and Erasures", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch63_chien_search_forney_and_erasures.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch63_chien_search_forney_and_erasures.py and
% prints the same lines, which tools/compare-routes.sh checks. The field is
% GF(16) with alpha^4 = alpha + 1, and field elements are printed as exponents of
% alpha, with "zero" for the element 0. A polynomial is a row of coefficients
% with the constant term first, and the zero polynomial is an empty row. A list
% of errors has one row per error, with the position and then the value.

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

function s = listed (v)
  if (isempty (v))
    s = 'none';
  else
    s = jn (v);
  end
end

function p = locator (positions)
  p = 1;
  for i = positions(:)'
    p = bitxor ([p, 0], [0, scaled(p, at (i))]);
  end
end

function out = places (poly)
  [ex, ~, M] = field ();
  v = poly(end) * ones (1, 15);
  x = ex(mod (-(0:14), 15) + 1);
  for k = (numel (poly) - 1):-1:1
    v = bitxor (M(16 * x + v + 1), poly(k));
  end
  out = find (v == 0) - 1;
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

function [q, r] = divide (f, g)
  g = trim (g);
  b = numel (g) - 1;
  e = numel (f) - 1 - b;
  lead = inverse (g(end));
  q = zeros (1, e + 1);
  for k = e:-1:0
    q(k + 1) = mul (f(k + b + 1), lead);
    j = (k + 1):(k + b + 1);
    f(j) = bitxor (f(j), scaled (g, q(k + 1)));
  end
  r = trim (f);
end

function y = value (poly, x)
  y = 0;
  for k = numel (poly):-1:1
    y = bitxor (mul (y, x), poly(k));
  end
end

function out = derivative (poly)
  out = poly(2:end);
  out(2:2:end) = 0;
  out = trim (out);
end

% The search: one row of registers and one sum for each position.

function [registers, total] = chien (poly, count)
  registers = zeros (count, numel (poly));
  total = zeros (1, count);
  now = poly;
  for i = 1:count
    registers(i, :) = now;
    for v = now
      total(i) = bitxor (total(i), v);
    end
    for k = 1:numel (now)
      now(k) = mul (now(k), at (-(k - 1)));
    end
  end
end

function n = constant_xors (c)
  n = -4;
  for j = 0:3
    n += sum (bitget (mul (c, 2 ^ j), 1:4));
  end
end

function s = sequence (errors, count, b)
  if (nargin < 3)
    b = 1;
  end
  s = zeros (1, count);
  for j = 1:count
    for e = 1:rows (errors)
      s(j) = bitxor (s(j), mul (errors(e, 2), at (errors(e, 1) * (b + j - 1))));
    end
  end
end

function s = binary (positions, count)
  s = sequence ([positions(:), ones(numel (positions), 1)], count);
end

function y = forney (evaluator, full, i, b)
  if (nargin < 4)
    b = 1;
  end
  x = at (-i);
  y = mul (value (evaluator, x), inverse (value (derivative (full), x)));
  y = mul (y, at (i * (1 - b)));
end

function out = modified (s, erased)
  out = times_ (locator (erased), trim (s));
  out = out(1:min (end, numel (s)));
  out = [out, zeros(1, numel (s) - numel (out))];
end

% The last quotient, remainder and multiplier of the Euclidean run on t(x) and
% x to the power numel (t), which stops at the first remainder of degree below
% limit.

function [q, r, u] = euclid (t, limit)
  q = zeros (1, 0);
  r1 = [zeros(1, numel (t)), 1];
  u1 = zeros (1, 0);
  r = trim (t);
  u = 1;
  while (numel (r) > limit)
    [q, r2] = divide (r1, r);
    u2 = plus_ (u1, times_ (q, u));
    r1 = r;
    u1 = u;
    r = r2;
    u = u2;
  end
end

% The outcome is 1 for a pattern found, 2 for a zero constant term, 3 for a
% remainder of too high a degree and 4 for too few usable roots. Each row of
% found holds a position and its value.

function [outcome, found, q, r, u] = decode (s, erased, b, limit)
  if (nargin < 3)
    b = 1;
  end
  count = numel (s);
  f = numel (erased);
  if (nargin < 4)
    limit = count - floor ((count - f) / 2);
  end
  found = [];
  [q, r, u] = euclid (modified (s, erased), limit);
  if (u(1) == 0)
    outcome = 2;
    return;
  end
  if (numel (r) >= numel (u) + f)
    outcome = 3;
    return;
  end
  c = inverse (u(1));
  small = scaled (u, c);
  where = places (small);
  for i = erased(:)'
    where(where == i) = [];
  end
  if (numel (where) != numel (small) - 1)
    outcome = 4;
    return;
  end
  outcome = 1;
  if (nargout > 1)
    evaluator = scaled (r, c);
    full = times_ (small, locator (erased));
    where = sort ([where, erased(:)']);
    found = zeros (numel (where), 2);
    for k = 1:numel (where)
      found(k, :) = [where(k), forney(evaluator, full, where(k), b)];
    end
  end
end

function s = pairs (found)
  c = cell (1, rows (found));
  for k = 1:rows (found)
    c{k} = sprintf ('%d:%s', found(k, 1), names (found(k, 2)));
  end
  s = strjoin (c, ' ');
end

function out = tally (erased, sequences, weight)
  out = zeros (1, 4);
  for k = 1:rows (sequences)
    j = decode (sequences(k, :), erased);
    out(j) += weight(k);
  end
end

function out = beyond (erased, errors)
  out = zeros (1, 4);
  rest = setdiff (0:14, erased);
  sets = nchoosek (rest, errors);
  for k = 1:rows (sets)
    for code = 0:(15 ^ (errors - 1) - 1)
      values = ones (errors, 1);
      for j = 2:errors
        values(j) = at (floor (code / 15 ^ (j - 2)));
      end
      m = decode (sequence ([sets(k, :)', values], 4), erased);
      out(m) += 15;
    end
  end
end

function n = patterns (f)
  total = 0;
  ways = 1;
  for e = 0:floor ((4 - f) / 2)
    total += ways * 15 ^ e;
    ways = ways * (15 - f - e) / (e + 1);
  end
  n = 16 ^ f * total;
end

% The Berlekamp-Massey algorithm of chapter 61: final length and register.

function [L, c] = synthesize (s)
  [~, ~, M] = field ();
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
  end
  c = trim (c);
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

function s = shape (r, u)
  s = [names(r), '|', names(u)];
end

% The chapter's examples. Words are rows with the coefficient of x^0 first.

two = [3, at(5); 10, at(9)];
three = [two; 6, at(2)];
running = [1, at(4), 1, at(5)];
kinds = {'found', 'constant', 'degree', 'roots'};
printf ('  %-66s %-16s chapter\n', 'quantity', 'computed');

section ('The search for the roots of the running example');
[registers, total] = chien (running, 15);
stated = {'0 4 0 5|8', '0 3 13 2|zero', '0 2 11 14|1', '0 1 9 11|10', '0 0 7 8|11', '0 14 5 5|3', '0 13 3 2|zero', ...
          '0 12 1 14|8', '0 11 14 11|3', '0 10 12 8|6', '0 9 10 5|9', '0 8 8 2|8', '0 7 6 14|12', ...
          '0 6 4 11|zero', '0 5 2 8|5'};
for i = 0:14
  same (sprintf ('registers and sum at position %d', i), [names(registers(i + 1, :)), '|', names(total(i + 1))], ...
        stated{i + 1});
end
same ('positions with sum zero', listed (find (total == 0) - 1), '1 6 13');
require ('each sum is the locator at alpha^(-i)', all (total == arrayfun (@(i) value (running, at (-i)), 0:14)));
same ('odd registers at position 1, added', names (bitxor (registers(2, 2), registers(2, 4))), '6');
last = max (nchoosek (0:14, 3), [], 2) + 1;
same ('positions tried up to the last error, all three-error patterns', sprintf ('%d/%d', sum (last), numel (last)), ...
      '5460/455');
same ('their mean', floor (sum (last) / numel (last)), 12);

section ('Operations of the search');
v = 3;
n = 15;
same ('power by power, Horner and search, n = 15, v = 3', tuple ((n - 1) * [2 * v - 1, v, v]), '(70, 42, 42)');
v = 8;
n = 255;
same ('the same for n = 255, v = 8', tuple ((n - 1) * [2 * v - 1, v, v]), '(3810, 2032, 2032)');
gates = arrayfun (@(k) constant_xors (at (-k)), 1:8);
same ('XOR gates of the multipliers by alpha^(-1) to alpha^(-8)', listed (gates), '1 3 6 8 9 8 6 6');
same ('XOR gates for the three registers', sum (gates(1:3)), 10);

section ('Forney''s formula on the two symbol errors');
s = sequence (two, 4);
same ('syndromes', names (s), '5 10 4 10');
full = locator ([3, 10]);
evaluator = modified (s, [3, 10]);
same ('locator', names (full), '0 12 13');
same ('evaluator', names (trim (evaluator)), '5 4');
same ('derivative of the locator', names (derivative (full)), '12');
same ('evaluator at the two roots', names ([value(evaluator, at (12)), value(evaluator, at (5))]), '2 6');
same ('values at positions 3 and 10', names ([forney(evaluator, full, 3), forney(evaluator, full, 10)]), '5 9');

section ('The same errors in a code whose first zero is 1');
s = sequence (two, 4, 0);
same ('syndromes', names (s), '6 5 10 4');
evaluator = modified (s, [3, 10]);
same ('evaluator', names (trim (evaluator)), '6 11');
same ('evaluator at the two roots', names ([value(evaluator, at (12)), value(evaluator, at (5))]), '14 11');
same ('quotients without the factor', names ([forney(evaluator, full, 3), forney(evaluator, full, 10)]), '2 14');
same ('values with the factor', names ([forney(evaluator, full, 3, 0), forney(evaluator, full, 10, 0)]), '5 9');

section ('Binary codes');
evaluator = times_ (running, binary ([1, 6, 13], 6));
evaluator = trim (evaluator(1:6));
same ('evaluator of the running example', names (evaluator), '4 zero 5');
same ('derivative of its locator', names (derivative (running)), '4 zero 5');
same ('value for syndromes 1 and alpha', names (forney (1, [1, at(1)], 1)), '14');

section ('One error and two erasures');
erased = [6, 10];
same ('erasure locator', names (locator (erased)), '0 7 1');
s = sequence (three, 4);
same ('syndromes', names (s), '4 11 8 14');
t = modified (s, erased);
same ('modified syndromes', names (t), '4 zero 7 10');
[outcome, found, q, r, u] = decode (s, erased);
same ('quotient', names (q), '2 5');
same ('remainder', names (r), '6 9 9');
c = inverse (u(1));
small = scaled (u, c);
evaluator = scaled (r, c);
same ('error locator', names (small), '0 3');
same ('evaluator', names (evaluator), '4 7 7');
full = times_ (small, locator (erased));
same ('product of the two locators', names (full), '0 4 8 4');
same ('its derivative', names (derivative (full)), '4 zero 4');
roots_ = [at(-3), at(-6), at(-10)];
same ('evaluator at positions 3, 6 and 10', names (arrayfun (@(x) value (evaluator, x), roots_)), '1 5 3');
same ('derivative at positions 3, 6 and 10', names (arrayfun (@(x) value (derivative (full), x), roots_)), '11 3 9');
same ('values', pairs (found), '3:5 6:2 10:9');
same ('outcome without the erasure information', kinds{decode(s, [])}, 'roots');
[~, register] = synthesize (t(3:4));
same ('register for the last two modified syndromes', names (register), '0 3');

section ('Every allowed number of errors and erasures, six syndromes');
seed = 63;
cases = 0;
both = trimmed = true;
for f = 0:6
  for e = 0:floor ((6 - f) / 2)
    for trial = 1:10
      order = 0:14;
      for k = 14:-1:1
        seed = mod (seed * 16807, 2147483647);
        j = mod (seed, k + 1);
        order([k + 1, j + 1]) = order([j + 1, k + 1]);
      end
      draw = zeros (e + f, 1);
      for k = 0:(e + f - 1)
        seed = mod (seed * 16807, 2147483647);
        if (k < e || mod (seed, 16) != 0)
          draw(k + 1) = at (seed);
        end
      end
      seed = mod (seed * 16807, 2147483647);
      b = mod (seed, 15);
      sent = sortrows ([order(1:(e + f))', draw]);
      erased = order((e + 1):(e + f));
      s = sequence (sent, 6, b);
      for limit = [6 - floor((6 - f) / 2), floor((6 - f) / 2) + f]
        [outcome, found] = decode (s, erased, b, limit);
        both = both && outcome == 1 && (isempty (sent) && isempty (found) || isequal (found, sent));
      end
      t = modified (s, erased);
      [L, small] = synthesize (t((f + 1):end));
      trimmed = trimmed && isequal (small, locator (order(1:e))) && L == e;
      cases += 1;
    end
  end
end
same ('patterns tried', cases, 160);
require ('the run returns each of them, with either stopping degree', both);
require ('the shortest register of the trimmed sequence is the error locator', trimmed);

section ('All 65536 syndrome sequences, by the number of erasures');
[sequences, weight] = symbol_sequences ();
stated = [3376, 3840, 58080, 240; 50176, 3840, 3840, 7680; 4096, 0, 61440, 0; 65536, 0, 0, 0];
for f = 1:4
  same (sprintf ('f = %d: found, constant term, degree, roots', f), tuple (tally (0:(f - 1), sequences, weight)), ...
        tuple (stated(f, :)));
  same (sprintf ('f = %d: patterns within the bound', f), patterns (f), stated(f, 1));
end
same ('f = 0: patterns within the bound', patterns (0), 23851);
share = arrayfun (@(f) sprintf ('%.2f', 100 * patterns (f) / 65536), 0:4, 'UniformOutput', false);
same ('percent accepted for f = 0 to 4', strjoin (share, ' '), '36.39 5.15 76.56 6.25 100.00');

section ('Patterns beyond the bound');
cases = {[6, 10], 2, 17550, 12870; 10, 2, 20475, 0; [3, 6, 10], 1, 180, 0; [3, 6, 10], 2, 14850, 990};
for k = 1:rows (cases)
  out = beyond (cases{k, 1}, cases{k, 2});
  same (sprintf ('f = %d, e = %d: patterns and wrong results', numel (cases{k, 1}), cases{k, 2}), ...
        tuple ([sum(out), out(1)]), tuple ([cases{k, 3:4}]));
end
[~, found] = decode (sequence (two, 4), [0, 6]);
same ('two errors with two needless erasures at 0 and 6', pairs (found), '0:3 6:14 12:6');

section ('Worked examples');
four = [1, at(12), at(9), at(12)];
[~, total] = chien (four, 15);
same ('four errors, sums of the search', names (total), '7 11 6 7 10 6 3 6 12 2 14 13 13 13 4');
same ('four errors, positions found', listed (places (four)), 'none');
s = sequence (two, 4);
same ('an erased symbol that was right, modified syndromes', names (modified (s, [6, 10])), '5 3 7 10');
[~, found, ~, r, u] = decode (s, [6, 10]);
same ('its remainder and multiplier', shape (r, u), '7 0 12|2 5');
same ('its values', pairs (found), '3:5 6:zero 10:9');

gone = [2, 5, 8, 11];
sent = fliplr ('101100100011110' - '0');
received = sent;
received(gone + 1) = 0;
received(7) = 1 - received(7);
same ('the binary word sent', char (fliplr (sent) + '0'), '101100100011110');
same ('with four erased bits set to 0 and one error', char (fliplr (received) + '0'), '101000001011010');
wrong = find (received != sent) - 1;
same ('positions that differ', listed (wrong), '2 6 8 11');
s = binary (wrong, 6);
same ('syndromes', names (s), '4 8 5 1 5 10');
same ('erasure locator', names (locator (gone)), '0 14 13 12 11');
same ('modified syndromes', names (modified (s, gone)), '4 13 14 12 3 9');
[~, found, ~, r, u] = decode (s, gone);
same ('remainder and multiplier', shape (r, u), '4 9 9 14|0 6');
same ('values', pairs (found), '2:0 5:zero 6:0 8:0 11:0');
received(gone + 1) = 1;
same ('with the erased bits set to 1, positions that differ', listed (find (received != sent) - 1), '5 6');

s = sequence (two, 4);
same ('one erasure at 0, two errors: modified syndromes', names (modified (s, 0)), '5 0 2 2');
[outcome, ~, ~, r, u] = decode (s, 0);
same ('remainder and multiplier', shape (r, u), '3 8 6|13 13');
same ('outcome', kinds{outcome}, 'degree');

section ('Exercises');
same ('search on 1 + a^7 x + a x^2', listed (places ([1, at(7), at(1)])), '6 10');
same ('last position from the product', names (mul (at (5), inverse (mul (at (1), at (6))))), '13');
s = [at(8), at(14), at(5), at(11)];
same ('value of the single error', names (forney (trim (modified (s, 6)), locator (6), 6)), '2');
s = sequence ([0, 1; 1, at(2); 2, at(1)], 4);
same ('three erasures: syndromes', names (s), '0 2 6 10');
same ('three erasures: locator', names (locator ([0, 1, 2])), '0 10 11 3');
same ('three erasures: modified syndromes', names (modified (s, [0, 1, 2])), '0 4 13 zero');
[~, found] = decode (s, [0, 1, 2]);
same ('three erasures: values', pairs (found), '0:0 1:2 2:1');
s = sequence (two, 4);
same ('one erasure at 10, one error: modified syndromes', names (modified (s, 10)), '5 5 8 11');
[~, found, ~, r, u] = decode (s, 10);
same ('remainder and multiplier', shape (r, u), '6 5|1 4');
same ('values', pairs (found), '3:5 10:9');
same ('chance that a random sequence passes, 2t = 4, f = 3', sprintf ('%d/%d', patterns (3), 16 ^ 4), '4096/65536');

printf ('\nAll chapter 63 numbers reproduced.\n');
