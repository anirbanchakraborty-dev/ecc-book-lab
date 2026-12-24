% Reproduce the numbers in chapter 82 of Error Correction Coding,
% "Distance and Catastrophic Encoders".
%
%   octave --no-window-system --norc --quiet octave/ch82_distance_and_catastrophic_encoders.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch82_distance_and_catastrophic_encoders.py and prints the same lines, which
% tools/compare-routes.sh checks.
%
% A generator is a number whose bits are the mask of m + 1 taps, newest message bit first. A polynomial is
% a number whose bit i is the coefficient of D to the power i. A state is a number of m bits, newest bit
% first, and row s + 1 of a table belongs to state s.

1;

function show (label, value, stated)
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function show_int (label, value, stated)
  show (label, sprintf ('%d', value), sprintf ('%d', stated));
end

function show_pair (label, value, stated)
  show (label, sprintf ('(%d, %d)', value), sprintf ('(%d, %d)', stated));
end

function head (title)
  printf ('== %s\n', title);
end

function text = listed (values)
  text = strjoin (arrayfun (@(v) sprintf ('%d', v), values, 'UniformOutput', false), ', ');
end

function n = pop (x)
  % the number of ones in each entry, for entries below 2^20
  persistent table
  if (isempty (table))
    table = zeros (1, 1024);
    for i = 0:9
      table += bitget (0:1023, i + 1);
    end
  end
  n = reshape (table(mod (x, 1024) + 1) + table(floor (x / 1024) + 1), size (x));
end

function d = degree (x)
  % the degree of each entry, and -1 for 0
  [~, d] = log2 (x);
  d -= 1;
  d(x == 0) = -1;
end

function g = gcds (a, b)
  % Euclid's algorithm on every pair of entries at once
  while (any (b(:)))
    low = degree (a) < degree (b);
    swap = a(low);
    a(low) = b(low);
    b(low) = swap;
    go = b > 0;
    a(go) = bitxor (a(go), b(go) .* 2 .^ (degree (a(go)) - degree (b(go))));
    low = b > a;
    swap = a(low);
    a(low) = b(low);
    b(low) = swap;
  end
  g = a;
end

function out = poly_times (a, b)
  out = 0;
  for i = 0:degree (b)
    if (bitget (b, i + 1))
      out = bitxor (out, a * 2 ^ i);
    end
  end
end

function out = poly_over (a, b)
  out = 0;
  while (a > 0)
    shift = 2 ^ (degree (a) - degree (b));
    out += shift;
    a = bitxor (a, b * shift);
  end
end

function out = turn (x, m)
  out = sum (bitget (x, 1:m+1) .* 2 .^ (m:-1:0));
end

function out = divided (p, q, n)
  out = mod (filter (p, q, [1, zeros(1, n - 1)]), 2);
end

function pairs = forward (u, g1, g2, m)
  pairs = [mod(filter (bitget (g1, m+1:-1:1), 1, u), 2); mod(filter (bitget (g2, m+1:-1:1), 1, u), 2)];
end

function text = spaced (pairs)
  text = strjoin (cellstr (char (pairs' + '0'))', ' ');
end

function [W, N] = branches (g1, g2, m)
  % column b + 1 holds the weights and the next states of the branches with message bit b
  window = (0:2^m-1)' + [0, 2^m];
  W = mod (pop (bitand (window, g1)), 2) + mod (pop (bitand (window, g2)), 2);
  N = floor (window / 2);
end

function on = zero_loops (W, N)
  % the states on loops without ones, by squaring the matrix of the branches without ones
  S = rows (W);
  A = zeros (S);
  for b = 1:columns (W)
    free = find (W(:, b) == 0);
    A(sub2ind ([S, S], free, N(free, b) + 1)) = 1;
  end
  for i = 1:ceil (log2 (S)) + 1
    A = double (A + A * A > 0);
  end
  on = find (diag (A))' - 1;
end

function [cost, order] = settle (W, N, starts, goals)
  % Dijkstra's search. The rows of starts hold a weight and a state
  S = rows (W);
  known = inf (1, S);
  for i = 1:rows (starts)
    known(starts(i, 2) + 1) = min (known(starts(i, 2) + 1), starts(i, 1));
  end
  open = true (1, S);
  order = zeros (0, 2);
  cost = inf;
  while (true)
    reach = known;
    reach(! open) = inf;
    [low, at] = min (reach);
    if (isinf (low))
      return;
    end
    open(at) = false;
    order(end + 1, :) = [at - 1, low];
    if (any (goals == at - 1))
      cost = low;
      return;
    end
    for b = 1:columns (W)
      after = N(at, b) + 1;
      known(after) = min (known(after), low + W(at, b));
    end
  end
end

function [cost, order] = shortest (g1, g2, m, goals)
  [W, N] = branches (g1, g2, m);
  if (isempty (goals))
    goals = zero_loops (W, N);
  end
  [cost, order] = settle (W, N, [W(1, 2), N(1, 2)], goals);
end

function next = relax (W, m, cost)
  % the least weight with which each state is entered, from the weights of the states before it
  S = 2 ^ m;
  after = (0:S-1)';
  before = 2 * mod (after, S / 2);
  bit = floor (after / (S / 2));
  if (m == 1)
    before = zeros (S, 1);
    bit = after;
  end
  one = before + 1;
  two = before + 2;
  next = min (cost(one) + W(one + S * bit), cost(two) + W(two + S * bit));
end

function out = column_distances (g1, g2, m, count)
  [W, N] = branches (g1, g2, m);
  cost = inf (2 ^ m, 1);
  cost(N(1, 2) + 1) = W(1, 2);
  out = zeros (1, count);
  out(1) = W(1, 2);
  for j = 2:count
    cost = relax (W, m, cost);
    out(j) = min (cost);
  end
end

function best = detour_distance (g1, g2, m)
  [W, N] = branches (g1, g2, m);
  cost = inf (2 ^ m, 1);
  cost(N(1, 2) + 1) = W(1, 2);
  while (true)
    next = min (cost, relax (W, m, cost));
    if (isequal (next, cost))
      break;
    end
    cost = next;
  end
  best = cost(1);
end

function [paths, ones1] = first_returns (g1, g2, m, top)
  % paths from the zero state to their first return and their message ones, for the weights 0 to top
  [W, N] = branches (g1, g2, m);
  S = 2 ^ m;
  P = O = zeros (S, top + 1);
  P(N(1, 2) + 1, W(1, 2) + 1) = 1;
  O(N(1, 2) + 1, W(1, 2) + 1) = 1;
  paths = ones1 = zeros (1, top + 1);
  after = (0:S-1)';
  before = 2 * mod (after, S / 2);
  bit = floor (after / (S / 2));
  if (m == 1)
    before = zeros (S, 1);
    bit = after;
  end
  while (true)
    paths += P(1, :);
    ones1 += O(1, :);
    P(1, :) = 0;
    O(1, :) = 0;
    if (! any (P(:)))
      return;
    end
    Q = R = zeros (S, top + 1);
    for e = 1:2
      from = before + e;
      w = W(from + S * bit);
      for shift = 0:2
        use = w == shift;
        if (any (use))
          moved = P(from(use), 1:end-shift);
          Q(use, 1+shift:end) += moved;
          R(use, 1+shift:end) += O(from(use), 1:end-shift) + bit(use) .* moved;
        end
      end
    end
    P = Q;
    O = R;
  end
end

function [total, bad, best, ranked, plain, partner] = search (m)
  size1 = 2 ^ (m + 1);
  top = 2 ^ m;
  probes = 1:2:255;
  table = zeros (numel (probes), size1);
  for i = 1:numel (probes)
    product = zeros (1, size1);
    for b = 0:7
      if (bitget (probes(i), b + 1))
        product = bitxor (product, (0:size1-1) * 2 ^ b);
      end
    end
    table(i, :) = pop (product);
  end
  [B, A] = meshgrid (0:size1-1, 0:size1-1);
  keep = B(:) >= A(:) & mod (max (mod (A(:), 2), mod (B(:), 2)), 2) == 1 & max (A(:), B(:)) >= top;
  A = A(keep);
  B = B(keep);
  ways = 1 + (A != B);
  prime = gcds (A, B) == 1;
  total = sum (ways);
  bad = sum (ways(! prime));
  A = A(prime);
  B = B(prime);
  bound = inf (size (A));
  for i = 1:numel (probes)
    bound = min (bound, reshape (table(i, A + 1) + table(i, B + 1), size (A)));
  end
  left = sortrows ([-bound, A, B]);
  best = 0;
  ties = zeros (0, 2);
  for i = 1:rows (left)
    if (-left(i, 1) < best)
      break;
    end
    found = detour_distance (left(i, 2), left(i, 3), m);
    if (found > best)
      best = found;
      ties = zeros (0, 2);
    end
    if (found == best)
      ties(end + 1, :) = left(i, 2:3);
    end
  end
  ranked = zeros (rows (ties), 4);
  for i = 1:rows (ties)
    [paths, ones1] = first_returns (ties(i, 1), ties(i, 2), m, best);
    ranked(i, :) = [ones1(best + 1), ties(i, :), paths(best + 1)];
  end
  ranked = sortrows (ranked);
  plain = 0;
  partner = 0;
  left = left(left(:, 2) == top | left(:, 3) == top, :);
  for i = 1:rows (left)
    if (-left(i, 1) < plain)
      break;
    end
    other = left(i, 2) + left(i, 3) - top;
    found = detour_distance (left(i, 2), left(i, 3), m);
    if (found > plain || (found == plain && other < partner))
      plain = found;
      partner = other;
    end
  end
end

% Encoders with several inputs. A matrix holds one row of polynomials for each of the two inputs.

function [W, N, out] = joint (G)
  % the direct form with two inputs. Column 1 + u1 + 2 u2 belongs to the inputs u1 and u2
  size1 = max (degree (G), [], 2);
  low = 2 ^ size1(1);
  high = 2 ^ size1(2);
  W = N = zeros (low * high, 4);
  out = zeros (low * high, 4, 3);
  for s = 0:low * high - 1
    past = [mod(s, low); floor(s / low)];
    for c = 0:3
      window = 2 * past + [mod(c, 2); floor(c / 2)];
      v = mod (sum (pop (bitand (repmat (window, 1, 3), G)), 1), 2);
      out(s + 1, c + 1, :) = v;
      W(s + 1, c + 1) = sum (v);
      N(s + 1, c + 1) = mod (window(1), low) + low * mod (window(2), high);
    end
  end
end

function out = minors (G)
  out = zeros (1, 3);
  at = [1, 2; 1, 3; 2, 3];
  for i = 1:3
    out(i) = bitxor (poly_times (G(1, at(i, 1)), G(2, at(i, 2))), poly_times (G(1, at(i, 2)), G(2, at(i, 1))));
  end
end

function out = matrix_product (X, Y)
  out = zeros (rows (X), columns (Y));
  for i = 1:rows (X)
    for j = 1:columns (Y)
      for k = 1:columns (X)
        out(i, j) = bitxor (out(i, j), poly_times (X(i, k), Y(k, j)));
      end
    end
  end
end

function text = named (value)
  if (value == 0)
    text = '0';
    return;
  end
  terms = {};
  for i = 0:degree (value)
    if (bitget (value, i + 1))
      if (i == 0)
        terms{end + 1} = '1';
      elseif (i == 1)
        terms{end + 1} = 'D';
      else
        terms{end + 1} = sprintf ('D^%d', i);
      end
    end
  end
  text = strjoin (terms, '+');
end

function text = names (values)
  text = strjoin (arrayfun (@named, values, 'UniformOutput', false), ', ');
end

function text = matrix_text (G)
  lines = {};
  for i = 1:rows (G)
    lines{i} = names (G(i, :));
  end
  text = strjoin (lines, ' | ');
end

function text = settled (order, m)
  parts = {};
  for i = 1:rows (order)
    parts{i} = sprintf ('%s:%d', dec2bin (order(i, 1), m), order(i, 2));
  end
  text = strjoin (parts, ' ');
end

function text = floats (form, values)
  text = strjoin (arrayfun (@(v) sprintf (form, v), values, 'UniformOutput', false), ', ');
end

head ('two encoders and one message');
eight = ones (1, 8);
show ('eight ones, generators 5 and 7', spaced (forward (eight, 5, 7, 2)), '11 10 01 01 01 01 01 01');
show ('eight ones, generators 5 and 6', spaced (forward (eight, 5, 6, 2)), '11 10 00 00 00 00 00 00');
show ('1 + D^2 over 1 + D', listed (divided ([1, 0, 1], [1, 1], 8)), '1, 1, 0, 0, 0, 0, 0, 0');
show ('1 + D over 1 + D', listed (divided ([1, 1], [1, 1], 8)), '1, 0, 0, 0, 0, 0, 0, 0');
show ('1 + D + D^2 over 1 + D', listed (divided ([1, 1, 1], [1, 1], 8)), '1, 0, 1, 1, 1, 1, 1, 1');
received = [1, 1, zeros(1, 14)];
sent = reshape (forward (eight, 5, 6, 2), 1, []);
show_int ('received 11 00 00 ..., distance from the zero sequence', sum (received), 2);
show_int ('the same, distance from the sequence of all ones', sum (received != sent), 1);
ended = arrayfun (@(k) sum (sum (forward ([ones(1, k), 0, 0], 5, 6, 2))), 2:40);
show ('ended words of 2 to 40 ones, generators 5 and 6, weights', listed (unique (ended)), '6');
ended = arrayfun (@(k) sum (sum (forward ([ones(1, k), 0, 0], 5, 7, 2))), [2, 10, 40]);
show ('ended words of 2, 10 and 40 ones, generators 5 and 7, weights', listed (ended), '6, 14, 44');

g171 = base2dec ('171', 8);
g133 = base2dec ('133', 8);
g117 = base2dec ('117', 8);
g155 = base2dec ('155', 8);

head ('column distances');
five = column_distances (5, 7, 2, 8);
show ('generators 5 and 7', listed (five), '2, 3, 3, 4, 4, 5, 5, 5');
show ('generators 5 and 6', listed (column_distances (5, 6, 2, 8)), '2, 3, 3, 3, 3, 3, 3, 3');
known = column_distances (g171, g133, 6, 41);
turned = column_distances (g117, g155, 6, 41);
show ('generators 171 and 133, distance profile', listed (known(1:7)), '2, 3, 3, 4, 4, 4, 4');
show ('generators 117 and 155, distance profile', listed (turned(1:7)), '2, 3, 3, 3, 4, 4, 5');
show ('117 and 155 are 171 and 133 reversed', sprintf ('[''%o'', ''%o'']', turn (g171, 6), turn (g133, 6)), '[''117'', ''155'']');
waits = @(columns, top) arrayfun (@(d) find (columns == d, 1), 3:2:top);
show ('pairs until the column distance is 3, 5, 7, 9, generators 5 and 7', listed (waits (five, 5)), '2, 6');
show ('pairs until the column distance is 3, 5, 7, 9, generators 171 and 133', listed (waits (known, 9)), '2, 8, 16, 20');
show ('pairs until the column distance is 3, 5, 7, 9, generators 117 and 155', listed (waits (turned, 9)), '2, 7, 14, 21');
show_pair ('pairs until the column distance is 10, both encoders', [find(known == 10, 1), find(turned == 10, 1)], [26, 24]);
show ('column distances 0 to 27, 171 and 133', listed (known(1:28)), '2, 3, 3, 4, 4, 4, 4, 5, 5, 5, 6, 6, 6, 6, 6, 7, 7, 8, 8, 9, 9, 9, 9, 9, 9, 10, 10, 10');
show ('column distances 0 to 27, 117 and 155', listed (turned(1:28)), '2, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 8, 8, 8, 8, 9, 9, 9, 10, 10, 10, 10, 10');

head ('the shortest path');
[cost, order] = shortest (5, 7, 2, 0);
show ('generators 5 and 7, settled states', settled (order, 2), '10:2 01:3 11:3 00:5');
show_int ('free distance, generators 5 and 7', cost, 5);
[cost, order] = shortest (5, 6, 2, []);
show ('generators 5 and 6, settled states', settled (order, 2), '10:2 01:3 11:3');
show_int ('free distance, generators 5 and 6', cost, 3);
show_int ('lightest detour, generators 5 and 6', detour_distance (5, 6, 2), 4);
[W, N] = branches (5, 6, 2);
show ('states on loops without ones, generators 5 and 6', strjoin (cellstr (dec2bin (zero_loops (W, N), 2))', ', '), '00, 11');
[cost, order] = shortest (g171, g133, 6, 0);
show_pair ('generators 171 and 133, free distance and states settled', [cost, rows(order)], [10, 64]);
show_int ('free distance, generators 15 and 17', shortest (13, 15, 3, []), 6);

head ('the tests on small encoders');
checked = same = limit = replaced = inside = slowest = equal_bad = 0;
for m = 1:4
  for g1 = 0:2^(m+1)-1
    for g2 = 0:2^(m+1)-1
      if (mod (g1, 2) + mod (g2, 2) == 0)
        continue;
      end
      checked += 1;
      p = turn (g1, m);
      q = turn (g2, m);
      common = gcds (p, q);
      power_of_d = common == 2 ^ degree (common);
      [W, N] = branches (g1, g2, m);
      loops = zero_loops (W, N);
      same += power_of_d == isequal (loops, 0);
      if (max (g1, g2) < 2 ^ m)
        continue;
      end
      inside += 1;
      free = settle (W, N, [W(1, 2), N(1, 2)], loops);
      cols = column_distances (g1, g2, m, 60);
      limit += cols(end) == free && all (diff (cols) >= 0);
      slowest = max (slowest, find (cols == free, 1) - 1);
      p = poly_over (p, common);
      q = poly_over (q, common);
      size1 = max (degree ([p, q]));
      if (size1 > 0)
        p = turn (p, size1);
        q = turn (q, size1);
        replaced += shortest (p, q, size1, []) == free && detour_distance (p, q, size1) == free;
      else
        replaced += free == p + q;
      end
      equal_bad += ! power_of_d && detour_distance (g1, g2, m) == free;
    end
  end
end
show_pair ('memory 1 to 4, pairs where the test and the loops agree', [same, checked], [1020, 1020]);
show_pair ('memory 1 to 4, pairs with a first tap where the limit is the free distance', [limit, inside], [765, 765]);
show_int ('largest index at which the limit is reached', slowest, 13);
show_pair ('the same pairs, free distance equal after dividing out the common factor', [replaced, inside], [765, 765]);
show_int ('catastrophic encoders whose lightest detour has the free distance', equal_bad, 42);
show_pair ('generators 6 and 11, free distance and lightest detour', [shortest(6, 9, 3, []), detour_distance(6, 9, 3)], [4, 4]);

head ('right inverses');
show ('(1 + D)(1 + D^2) + D(1 + D + D^2)', listed (mod ([conv([1, 1], [1, 0, 1]), 0] + [conv([0, 1], [1, 1, 1]), 0], 2)), '1, 0, 0, 0, 0');
show ('(1 + D^2) + (1 + D + D^2)', listed (mod ([1, 0, 1] + [1, 1, 1], 2)), '0, 1, 0');
show_int ('greatest common divisor of 171 and 133', gcds (turn (g171, 6), turn (g133, 6)), 1);
show ('greatest common divisor of 17 and 11', named (gcds (turn (15, 3), turn (9, 3))), '1+D');
show ('greatest common divisor of 16 and 11', named (gcds (turn (14, 3), turn (9, 3))), '1+D+D^2');
show_pair ('generators 16 and 11, free distance and lightest detour', [shortest(14, 9, 3, []), detour_distance(14, 9, 3)], [3, 5]);
show ('message 1/(1 + D + D^2)', listed (divided (1, [1, 1, 1], 9)), '1, 1, 0, 1, 1, 0, 1, 1, 0');
show_pair ('generators 17 and 11, free distance and lightest detour', [shortest(15, 9, 3, []), detour_distance(15, 9, 3)], [5, 6]);

head ('two inputs and three outputs');
small = [3, 2, 1; 2, 1, 1];
basic = [small(1, :); bitxor(small(2, :), 2 * small(1, :))];
reduced = [bitxor(small(1, :), small(2, :)); basic(2, :)];
show ('minimal matrix', matrix_text (small), '1+D, D, 1 | D, 1, 1');
show ('basic matrix', matrix_text (basic), '1+D, D, 1 | D^2, 1+D^2, 1+D');
show ('reduced matrix', matrix_text (reduced), '1, 1+D, 0 | D^2, 1+D^2, 1+D');
cases = {'minimal', small, '(''1+D+D^2, 1, 1+D'', 1, 2, 2, 4)', 1; ...
         'basic', basic, '(''1+D+D^2, 1, 1+D'', 1, 2, 3, 8)', 1; ...
         'reduced', reduced, '(''1+D^3, 1+D, 1+D^2'', 3, 3, 3, 8)', 2};
for i = 1:3
  name = cases{i, 1};
  G = cases{i, 2};
  found = minors (G);
  common = gcds (gcds (found(1), found(2)), found(3));
  outer = sum (max (degree (G), [], 2));
  value = sprintf ('(''%s'', %d, %d, %d, %d)', names (found), common, max (degree (found)), outer, 2 ^ outer);
  show ([name, ': minors, their divisor, internal and external degree, states'], value, cases{i, 3});
  [W, N] = joint (G);
  loops = zero_loops (W, N);
  starts = [W(1, 2:4)', N(1, 2:4)'];
  show_pair ([name, ': free distance and lightest detour'], [settle(W, N, starts, loops), settle(W, N, starts, 0)], [3, 3]);
  show_int ([name, ': states on loops without ones'], numel (loops), cases{i, 4});
end
show ('minimal matrix times its right inverse', matrix_text (matrix_product (small, [1, 1; 0, 0; 2, 3])), '1, 0 | 0, 1');
show ('the change of rows, determinant', named (bitxor (poly_times (1, 1), poly_times (1, 2))), '1+D');
answers = {'False', 'True'};
show ('the change of rows gives the reduced matrix', answers{isequal(matrix_product ([1, 1; 2, 1], small), reduced) + 1}, 'True');
[~, N, out] = joint (reduced);
state = 0;
seen = {};
for t = 0:6
  c = (t > 0) + 2;
  seen{end + 1} = sprintf ('%d', out(state + 1, c + 1, :));
  state = N(state + 1, c + 1);
end
show ('messages 0111111 and 1111111 through the reduced matrix', strjoin (seen, ' '), '011 100 000 000 000 000 000');

head ('search over rate one half');
% The error coefficients for 32 to 256 states in the table of Forney's notes.
notes = [0, 0, 0, 0, 5, 46, 6, 10];
published = {'', '5 7', '15 17', '23 35', '53 75', '133 171', '247 371', '561 753'};
stated = {'(9, 3, 3, ''1, 3'', 1, 1, 3, ''3'')', ...
          '(36, 12, 5, ''5, 7'', 1, 1, 4, ''7'')', ...
          '(144, 48, 6, ''13, 17'', 1, 2, 4, ''7'')', ...
          '(576, 192, 7, ''23, 33'', 2, 4, 5, ''27'')', ...
          '(2304, 768, 8, ''53, 75'', 1, 2, 6, ''57'')', ...
          '(9216, 3072, 10, ''117, 155'', 11, 36, 6, ''57'')', ...
          '(36864, 12288, 10, ''223, 367'', 1, 2, 7, ''267'')', ...
          '(147456, 49152, 12, ''435, 657'', 11, 33, 8, ''557'')'};
listing = [0, 0, 0; 5, 1, 1; 6, 1, 2; 7, 2, 4; 8, 1, 2; 10, 11, 36; 10, 1, 2; 12, 11, 33];
for m = 1:8
  [total, bad, best, ranked, plain, partner] = search (m);
  value = sprintf ('(%d, %d, %d, ''%o, %o'', %d, %d, %d, ''%o'')', total, bad, best, ranked(1, 2), ranked(1, 3), ranked(1, 4), ranked(1, 1), plain, partner);
  show (sprintf ('K = %d: encoders, catastrophic, best distance, generators, detours, ones, systematic', m + 1), value, stated{m});
  if (m > 1)
    names1 = strsplit (published{m}, ' ');
    pair = [base2dec(names1{1}, 8), base2dec(names1{2}, 8)];
    entry = ranked(ranked(:, 2) == pair(1) & ranked(:, 3) == pair(2), :);
    show (sprintf ('K = %d: published generators %s, %s, distance, detours, ones', m + 1, names1{1}, names1{2}), ...
          sprintf ('(%d, %d, %d)', best, entry(4), entry(1)), sprintf ('(%d, %d, %d)', listing(m, :)));
  end
  if (m > 4)
    answers = {'False', 'True'};
    show (sprintf ('K = %d: some pair with the best distance has %d message ones, and the fewest', m + 1, notes(m)), ...
          sprintf ('(%s, %d)', answers{any(ranked(:, 1) == notes(m)) + 1}, min (ranked(:, 1))), ...
          sprintf ('(%s, %d)', answers{(m < 8) + 1}, listing(m, 3)));
  end
  if (m == 8)
    entry = ranked(ranked(:, 2) == base2dec ('457', 8) & ranked(:, 3) == base2dec ('755', 8), :);
    show ('K = 9: generators 457, 755, distance, detours, ones', ...
          sprintf ('(%d, %d, %d)', best, entry(4), entry(1)), '(12, 10, 40)');
  end
  [X, Y] = meshgrid (2^m+1:2:2^(m+1)-1);
  both = sum (gcds (X(:), Y(:)) != 1);
  show_int (sprintf ('K = %d: catastrophic with all four end taps, of %d', m + 1, 4 ^ (m - 1)), both, (4 ^ (m - 1) + 2) / 3);
end

head ('high signal-to-noise ratio');
[~, ones1] = first_returns (g171, g133, 6, 14);
show ('message ones, 171 and 133, weights 10, 12, 14', listed (ones1(11:2:15)), '36, 211, 1404');
ratios = [2, 6];
stated = {'1.23e-03, 1.37e-03, 1.73e-03', '5.04e-09, 5.05e-10, 5.82e-11'};
shares = {'1.106, 1.405', '0.100, 0.012'};
for i = 1:2
  d = [10, 12, 14];
  terms = ones1(d + 1) .* erfc (sqrt (d * 10 ^ (ratios(i) / 10) / 2)) / 2;
  show (sprintf ('terms at %d dB, weights 10, 12, 14', ratios(i)), floats ('%.2e', terms), stated{i});
  show (sprintf ('terms 12 and 14 over term 10 at %d dB', ratios(i)), floats ('%.3f', terms(2:3) / terms(1)), shares{i});
end
show ('10 log10 of d/2 for d = 5 and 10', floats ('%.2f', 10 * log10 ([5, 10] / 2)), '3.98, 6.99');
printf ('All chapter 82 numbers reproduced.\n');
