% Reproduce every number in chapter 61 of Error Correction Coding,
% "The Berlekamp-Massey Algorithm", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch61_berlekamp_massey_algorithm.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch61_berlekamp_massey_algorithm.py and prints
% the same lines, which tools/compare-routes.sh checks. The field is GF(16) with
% alpha^4 = alpha + 1, and field elements are printed as exponents of alpha,
% with "zero" for the element 0.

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
    q = zeros (1, numel (p));
    for k = 1:numel (p)
      q(k) = mul (p(k), at (i));
    end
    p = bitxor ([p, 0], [0, q]);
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

function out = times_mod (a, b, n)
  out = zeros (1, n);
  for i = 1:numel (a)
    for j = 1:numel (b)
      if (i + j - 1 <= n)
        out(i + j - 1) = bitxor (out(i + j - 1), mul (a(i), b(j)));
      end
    end
  end
end

% Identity k: S_k + L_1 S_(k-1) + ... + k L_k.

function v = newton (poly, s, k)
  v = 0;
  if (mod (k, 2) == 1 && k < numel (poly))
    v = poly(k + 1);
  end
  for i = 1:min (k, numel (poly))
    v = bitxor (v, mul (poly(i), s(k - i + 1)));
  end
end

function c = elimination_cost (m)
  c = (m - 1) * m * (2 * m - 1) / 6 + m * (m - 1) + m * (m + 1) / 2;
end

% The algorithm. Each column of the result is one step: d holds the
% discrepancies, len the lengths, polys the registers (length + 1 entries each,
% so zero taps are kept), ms the values of m, and tally the multiplications and
% inversions. With stride 2 only S_1, S_3, S_5, ... are examined.

function [d, len, polys, ms, tally] = synthesize (s, stride)
  if (nargin < 2)
    stride = 1;
  end
  [~, ~, M] = field ();
  at_n = 0:stride:(numel (s) - 1);
  d = len = ms = zeros (1, numel (at_n));
  polys = cell (1, numel (at_n));
  tally = [0 0];
  c = 1;
  L = 0;
  b = 1;
  Lb = 0;
  b_inverse = 1;
  m = -1;
  for k = 1:numel (at_n)
    n = at_n(k);
    v = 0;
    for i = 0:L
      v = bitxor (v, M(c(i + 1) + 1, s(n - i + 1) + 1));
    end
    tally(1) += L;
    if (v != 0)
      f = M(v + 1, b_inverse + 1);
      tally(1) += 1 + Lb;
      changed = (2 * L <= n);
      if (changed)
        new_length = n + 1 - L;
      else
        new_length = L;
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
        tally(2) += 1;
      end
      c = new;
      L = new_length;
    end
    d(k) = v;
    len(k) = L;
    ms(k) = m;
    polys{k} = c;
  end
end

function p = final (s, stride)
  if (nargin < 2)
    stride = 1;
  end
  [~, ~, polys] = synthesize (s, stride);
  p = polys{end};
end

function v = verdict (s, stride)
  if (nargin < 2)
    stride = 1;
  end
  p = final (s, stride);
  v = [numel(p) - 1, find(p, 1, 'last') - 1, numel(places (p))];
end

function t = cost (s, stride)
  if (nargin < 2)
    stride = 1;
  end
  [~, ~, ~, ~, t] = synthesize (s, stride);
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

% The symbol sequences of length 4 whose first nonzero entry is 1.

function out = scaled_sequences ()
  all_of = zeros (16 ^ 4, 4);
  v = (0:(16 ^ 4 - 1))';
  for k = 4:-1:1
    all_of(:, k) = mod (v, 16);
    v = floor (v / 16);
  end
  keep = false (rows (all_of), 1);
  for r = 1:rows (all_of)
    f = find (all_of(r, :), 1);
    keep(r) = ! isempty (f) && all_of(r, f) == 1;
  end
  out = all_of(keep, :);
end

% A table is a 6 by 6 by 16 array indexed by length, degree and roots plus 1.

function s = table_text (t)
  c = {};
  for a = 1:6
    for b = 1:6
      for r = 1:16
        if (t(a, b, r) > 0)
          c{end + 1} = sprintf ('%d%d%d:%d', a - 1, b - 1, r - 1, t(a, b, r));
        end
      end
    end
  end
  s = strjoin (c, ' ');
end

function n = pick (t, rule)
  n = 0;
  for a = 1:6
    for b = 1:6
      for r = 1:16
        if (t(a, b, r) > 0 && rule (a - 1, b - 1, r - 1))
          n += t(a, b, r);
        end
      end
    end
  end
end

function s = regular (count, stride)
  s = 1;
  for j = 2:count
    if (stride == 2 && mod (j, 2) == 0)
      s(j) = raised (s(j / 2), 2);
      continue;
    end
    p = final (s);
    v = 1;
    for i = 1:(numel (p) - 1)
      v = bitxor (v, mul (p(i + 1), s(j - i)));
    end
    s(j) = v;
  end
end

function t = tap_rows (k)
  v = (0:(2 ^ k - 1))';
  t = zeros (2 ^ k, k);
  for i = k:-1:1
    t(:, i) = mod (v, 2);
    v = floor (v / 2);
  end
end

function ok = generators (t, s)
  k = columns (t);
  n = numel (s);
  ok = true (rows (t), 1);
  for j = (k + 1):n
    if (k == 0)
      ok = ok & (s(j) == 0);
    else
      ok = ok & (mod (t * s(j - (1:k))(:), 2) == s(j));
    end
  end
end

function [k, found] = brute (s)
  for k = 0:numel (s)
    found = sum (generators (tap_rows (k), s));
    if (found > 0)
      return;
    end
  end
end

function show (s, stated, stride)
  if (nargin < 3)
    stride = 1;
  end
  [d, len, polys] = synthesize (s, stride);
  for k = 1:numel (d)
    same (sprintf ('step %d: discrepancy, length, register', (k - 1) * stride + 1),
          sprintf ('%s | %d | %s', names (d(k)), len(k), names (polys{k})), stated{k});
  end
end

function opening ()
  section ('Which register makes these syndromes?');
  s = binary ([1 6 13], 6);
  same ('exponents of S1 to S6 for errors at 1, 6 and 13', names (s), '4 8 9 1 0 3');
  c = mul (s(2), inverse (s(1)));
  same ('one stage: the tap that turns S1 into S2', names (c), '4');
  same ('one stage: the value predicted for S3', names (mul (c, s(2))), '12');
  a = at (4);
  b = at (4);
  require ('two stages with taps 4 and 4 produce S3 and S4', ...
           bitxor (mul (a, s(2)), mul (b, s(1))) == s(3) && bitxor (mul (a, s(3)), mul (b, s(2))) == s(4));
  fit = 0;
  for x = 0:15
    for y = 0:15
      fit += bitxor (mul (x, s(2)), mul (y, s(1))) == s(3) && bitxor (mul (x, s(3)), mul (y, s(2))) == s(4);
    end
  end
  same ('two stages: number of tap pairs that produce S3 and S4', fit, 1);
  same ('two stages: the value predicted for S5', names (bitxor (mul (a, s(4)), mul (b, s(3)))), '7');
  t = [at(4), 1, at(5)];
  made = zeros (1, 3);
  for j = 4:6
    for i = 1:3
      made(j - 3) = bitxor (made(j - 3), mul (t(i), s(j - i)));
    end
  end
  same ('three stages with taps 4, 0, 5: S4, S5 and S6', names (made), '1 0 3');
end

function by_hand ()
  section ('The run on three errors');
  s = binary ([1 6 13], 6);
  show (s, {'4 | 1 | 0 4', 'zero | 1 | 0 4', '8 | 2 | 0 4 4', 'zero | 2 | 0 4 4', '9 | 3 | 0 4 0 5', ...
            'zero | 3 | 0 4 0 5'});
  [d, ~, polys, ms] = synthesize (s);
  same ('factor at step 3', names (mul (d(3), inverse (d(1)))), '4');
  same ('factor at step 5', names (mul (d(5), inverse (d(3)))), '1');
  same ('m after each step', ms, '0 0 2 2 4 4');
  same ('error positions from the final register', places (polys{end}), '1 6 13');
  section ('The run on two errors');
  s = binary ([4 10], 6);
  show (s, {'2 | 1 | 0 2', 'zero | 1 | 0 2', '1 | 2 | 0 2 14', 'zero | 2 | 0 2 14', 'zero | 2 | 0 2 14', ...
            'zero | 2 | 0 2 14'});
  same ('error positions from the final register', places (final (s)), '4 10');
end

function shortest ()
  section ('Shortest and unique, by exhaustion over binary sequences');
  wrong = ambiguous = total = 0;
  for n = 1:8
    list = tap_rows (n);
    for r = 1:rows (list)
      s = list(r, :);
      total += 1;
      [~, len] = synthesize (s);
      [least, found] = brute (s);
      wrong += len(end) != least;
      ambiguous += (found == 1) != (2 * least <= n);
    end
  end
  same ('binary sequences of 1 to 8 symbols', total, 510);
  same ('sequences whose length is not the smallest', wrong, 0);
  same ('sequences that break the uniqueness rule', ambiguous, 0);
  s = [1 0 1 0 0];
  [~, len, polys] = synthesize (s);
  same ('sequence 1 0 1 0 0: lengths', len, '1 1 2 2 3');
  same ('sequence 1 0 1 0 0: final register', polys{end}, '1 0 0 0');
  t = tap_rows (3);
  t = t(generators (t, s), :);
  text = '';
  for r = 1:rows (t)
    text = [text, ' ', sprintf('%d', t(r, :))];
  end
  same ('sequence 1 0 1 0 0: registers of length 3', strtrim (text), '000 101');
end

function key_equation ()
  section ('The locator polynomial from the syndromes');
  good = total = 0;
  for w = 0:3
    if (w == 0)
      list = zeros (1, 0);
    else
      list = nchoosek (0:14, w);
    end
    for r = 1:rows (list)
      s = binary (list(r, :), 6);
      p = locator (list(r, :));
      total += 1;
      good += isequal (final (s), p) && isequal (final (s, 2), p);
    end
  end
  same ('binary patterns of at most 3 errors', total, 576);
  same ('patterns for which both forms return the locator polynomial', good, 576);
  good = total = 0;
  for i = 0:14
    total += 1;
    good += isequal (final (spectrum ([i 1], 4)), locator (i));
  end
  list = nchoosek (0:14, 2);
  for r = 1:rows (list)
    p = locator (list(r, :));
    for y = 1:15
      total += 1;
      good += isequal (final (spectrum ([list(r, :)', [1; y]], 4)), p);
    end
  end
  same ('symbol patterns of 1 or 2 errors, first value 1', total, 1590);
  same ('the same with all 15 first values', 15 * total, 23850);
  same ('of the 1590, patterns that return the locator polynomial', good, 1590);
  s = binary ([1 6 13], 6);
  same ('product of the final register and S(x), modulo x^6', names (times_mod (final (s), s, 6)), ...
        '4 zero 5 zero zero zero');
end

function binary_form (words)
  section ('The form for binary codes');
  zero = identities = agree = 0;
  for r = 1:rows (words)
    s = words(r, :);
    [d, ~, polys] = synthesize (s);
    zero += ! any (d(2:2:end));
    ok = true;
    for j = 1:numel (polys)
      for k = 1:j
        ok = ok && newton (polys{j}, s, k) == 0;
      end
    end
    identities += ok;
    agree += isequal (final (s, 2), polys{end});
  end
  same ('values of S1, S3 and S5', rows (words), 1024);
  same ('values with zero discrepancies at steps 2, 4 and 6', zero, 1024);
  same ('values with every Newton identity satisfied at every step', identities, 1024);
  same ('values for which the two forms end in the same register', agree, 1024);
  show (binary ([1 6 13], 6), {'4 | 1 | 0 4', '8 | 2 | 0 4 4', '9 | 3 | 0 4 0 5'}, 2);
end

function too_many (words, symbols)
  section ('More errors than the code corrects');
  s = binary (0:3, 6);
  same ('errors at 0, 1, 2 and 3: exponents of S1 to S6', names (s), '12 9 12 3 0 9');
  show (s, {'12 | 1 | 0 12', '4 | 2 | 0 12 7', '4 | 3 | 0 12 9 12'}, 2);
  same ('length, degree, roots', tuple (verdict (s)), '(3, 3, 0)');
  s = binary ([0 1 2 4], 6);
  same ('errors at 0, 1, 2 and 4: length, degree, roots', tuple (verdict (s)), '(3, 3, 3)');
  same ('positions of the roots', places (final (s)), '5 8 10');
  t = zeros (6, 6, 16);
  for r = 1:rows (words)
    v = verdict (words(r, :), 2) + 1;
    t(v(1), v(2), v(3)) += 1;
  end
  same ('syndromes by (length, degree, roots)', table_text (t), ...
        '000:1 111:15 222:105 330:400 333:455 441:30 444:15 555:3');
  same ('syndromes with length at most 3 and as many roots', pick (t, @(a, b, r) a == r && a <= 3), 576);
  same ('syndromes that fail by the number of roots alone', t(4, 4, 1), 400);
  same ('syndromes that fail by the length', pick (t, @(a, b, r) a > 3), 48);
  same ('patterns behind the failures, 32 for each syndrome', 32 * (400 + 48), 14336);
  t = zeros (6, 6, 16);
  t(1, 1, 1) = 1;
  for r = 1:rows (symbols)
    v = verdict (symbols(r, :)) + 1;
    t(v(1), v(2), v(3)) += 15;
  end
  same ('symbol code, syndromes by (length, degree, roots)', table_text (t), ...
        '000:1 100:15 111:225 200:240 211:3375 220:30600 221:3600 222:23625 330:1320 331:1980 333:540 441:15');
  same ('symbol code, syndromes that decode', pick (t, @(a, b, r) a == r && a <= 2), 23851);
  same ('symbol code, length above 2', pick (t, @(a, b, r) a > 2), 3855);
  same ('symbol code, length at most 2, degree below the length', pick (t, @(a, b, r) b < a && a <= 2), 3630);
  same ('symbol code, length and degree agree but roots are missing', ...
        pick (t, @(a, b, r) r < b && b == a && a <= 2), 34200);
  same ('symbol code, failures in all', 16 ^ 4 - 23851, 41685);
end

function operations (words, symbols)
  section ('Counting operations');
  same ('three errors: multiplications and inversions', tuple (cost (binary ([1 6 13], 6))), '(13, 3)');
  same ('three errors, form for binary codes', tuple (cost (binary ([1 6 13], 6), 2)), '(7, 3)');
  same ('two errors, form for binary codes', tuple (cost (binary ([4 10], 6), 2)), '(5, 2)');
  ok = true;
  for t = 1:16
    s = regular (2 * t, 1);
    z = regular (2 * t, 2);
    [~, len] = synthesize (s);
    ok = ok && isequal (len, floor (((1:(2 * t)) + 1) / 2));
    ok = ok && isequal (cost (s), [2 * t * t + 1, t]) && isequal (cost (z, 2), [t * t - t + 1, t]);
  end
  require ('regular case for t = 1 to 16: 2t^2 + 1 and t^2 - t + 1', ok);
  stated = {2, '9 10 3 4 6'; 3, '19 21 7 9 17'; 4, '33 36 13 16 36'; 8, '129 136 57 64 232'; ...
            16, '513 528 241 256 1616'};
  for r = 1:rows (stated)
    t = stated{r, 1};
    same (sprintf ('t = %d: regular, bound, binary regular, binary bound, elimination', t), ...
          [2 * t * t + 1, t * (2 * t + 1), t * t - t + 1, t * t, elimination_cost(t)], stated{r, 2});
  end
  most = [0 0];
  for r = 1:rows (words)
    most = max (most, [cost(words(r, :))(1), cost(words(r, :), 2)(1)]);
  end
  same ('largest count over the 1024 values, general form', most(1), 13);
  same ('largest count over the 1024 values, binary form', most(2), 7);
  most = 0;
  for r = 1:rows (symbols)
    most = max (most, cost (symbols(r, :))(1));
  end
  same ('largest count over all symbol sequences with t = 2', most, 9);
end

function examples ()
  section ('Worked examples');
  s = spectrum ([3, at(5); 10, at(9)], 4);
  same ('two symbol errors: exponents of S1 to S4', names (s), '5 10 4 10');
  show (s, {'5 | 1 | 0 5', 'zero | 1 | 0 5', '1 | 2 | 0 5 11', '0 | 2 | 0 12 13'});
  same ('factor at step 4', names (mul (1, inverse (at (1)))), '14');
  same ('positions', places (final (s)), '3 10');
  s = spectrum ([6, at(2)], 4);
  same ('one symbol error: exponents of S1 to S4', names (s), '8 14 5 11');
  show (s, {'8 | 1 | 0 8', '7 | 1 | 0 6', 'zero | 1 | 0 6', 'zero | 1 | 0 6'});
  s = binary ([0 5 10], 6);
  same ('errors at 0, 5 and 10: exponents of S1 to S6', names (s), 'zero zero 0 zero zero 0');
  [~, len, polys] = synthesize (s);
  same ('lengths', len, '0 0 3 3 3 3');
  same ('final register', names (polys{end}), '0 zero zero 0');
  s = spectrum ([0, 1; 1, at(2); 2, at(1)], 4);
  same ('three symbol errors: exponents of S1 to S4', names (s), '0 2 6 10');
  show (s, {'0 | 1 | 0 0', '8 | 1 | 0 2', '12 | 2 | 0 2 12', '7 | 2 | 0 4 zero'});
  same ('factors at steps 2, 3 and 4', names ([at(8), at(12), mul(at (7), inverse (at (12)))]), '8 12 10');
  same ('length, degree, roots', tuple (verdict (s)), '(2, 1, 1)');
  same ('position of the root', places (final (s)), '4');
  same ('multiplications and inversions', tuple (cost (s)), '(9, 2)');
end

function exercises ()
  section ('Exercises');
  s = binary (5, 6);
  show (s, {'5 | 1 | 0 5', 'zero | 1 | 0 5', 'zero | 1 | 0 5', 'zero | 1 | 0 5', 'zero | 1 | 0 5', ...
            'zero | 1 | 0 5'});
  same ('one error at 5: exponents of S1 to S6', names (s), '5 10 0 5 10 0');
  [d, len, polys] = synthesize ([1 1 0 1]);
  same ('sequence 1 1 0 1: lengths', len, '1 1 2 2');
  same ('sequence 1 1 0 1: discrepancies', d, '1 0 1 0');
  same ('sequence 1 1 0 1: register', polys{end}, '1 1 1');
  [k, found] = brute ([0 0 0 1]);
  same ('sequence 0 0 0 1: length and number of registers', tuple ([k, found]), '(4, 16)');
  s = binary ([3 8 10], 6);
  same ('errors at 3, 8 and 10: exponents of S1, S3 and S5', names (s(1:2:end)), '9 0 zero');
  show (s, {'9 | 1 | 0 9', '11 | 2 | 0 9 2', '8 | 3 | 0 9 7 6'}, 2);
  same ('factors', names ([mul(at (11), inverse (at (9))), mul(at (8), inverse (at (11)))]), '2 12');
  s = [0 0 0 0 1 0];
  same ('S1 = S3 = 0 and S5 = 1: length, degree, roots', tuple (verdict (s)), '(5, 5, 5)');
  same ('positions of the five roots', places (final (s)), '0 3 6 9 12');
  same ('syndromes of errors at 0, 3, 6, 9 and 12', names (binary ([0 3 6 9 12], 6)), ...
        'zero zero zero zero 0 zero');
  show (binary ([0 1 2 4], 6), {'2 | 1 | 0 2', '5 | 2 | 0 2 3', '11 | 3 | 0 2 2 8'}, 2);
end

printf ('  %-66s %-16s chapter\n', 'quantity', 'computed');
words = binary_word_syndromes ();
symbols = scaled_sequences ();
opening ();
by_hand ();
shortest ();
key_equation ();
binary_form (words);
too_many (words, symbols);
operations (words, symbols);
examples ();
exercises ();
printf ('\nAll chapter 61 numbers reproduced.\n');
