% Reproduce the numbers in chapter 84 of Error Correction Coding, "Puncturing and Tail-Biting".
%
%   octave --no-window-system --norc --quiet octave/ch84_puncturing_and_tail_biting.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch84_puncturing_and_tail_biting.py and prints the same lines, which tools/compare-routes.sh checks.
%
% A code is a structure with its memory m, its number of states S, and tables over the states. Column x + 1
% of before, a and b belongs to the branch that drops the bit x: before is the state it leaves, and a and b
% are its outputs. A state is a number of m bits, newest message bit first, and column s + 1 of a table
% belongs to state s. A set of N patterns of period p is an array of N x p x 2 zeros and ones, and the
% searches over patterns work on all N at once. The decoders work on all rows of received values at once.

1;

function show (label, value)
  global STATED USED
  stated = 'nothing';
  if (isKey (STATED, label))
    stated = STATED(label);
  end
  USED{end+1} = label;
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function head (title)
  printf ('== %s\n', title);
end

function name = data_file (name)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch84', name);
end

function read_stated ()
  global STATED USED
  STATED = containers.Map ();
  USED = {};
  rows = strsplit (fileread (data_file ('stated.txt')), "\n");
  for i = 1:numel (rows)
    row = rows{i};
    if (isempty (row) || row(1) == '#')
      continue;
    end
    cut = strfind (row, ': ')(end);
    STATED(row(1:cut-1)) = row(cut+2:end);
  end
end

function s = listed (form, values)
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function s = digits (bits)
  s = char (bits(:).' + '0');
end

function s = paired (bits)
  s = strjoin (cellstr (reshape (digits (bits), 2, [])')', ' ');
end

function c = code (g1, g2, m, name)
  c.m = m;
  c.S = 2^m;
  c.name = name;
  c.g1 = g1;
  c.g2 = g2;
  c.before = zeros (c.S, 2);
  for x = 0:1
    n = (0:c.S-1)';
    bit = floor (n / (c.S / 2));
    c.before(:, x+1) = mod (2 * n + x, c.S);
    register = bit * c.S + c.before(:, x+1);
    c.a(:, x+1) = parity (bitand (register, g1), m + 1);
    c.b(:, x+1) = parity (bitand (register, g2), m + 1);
  end
  c.bit = bit;
end

function p = parity (values, width)
  p = zeros (size (values));
  for i = 1:width
    p = xor (p, bitget (values, i));
  end
  p = double (p);
end

function M = messages (k)
  r = (0:2^k-1)';
  M = zeros (2^k, k);
  for i = 1:k
    M(:, i) = bitget (r, k + 1 - i);
  end
end

function words = encode_from (bits, first, c)
  % the words of rows of message bits, whose m earlier bits, oldest first, are the rows of first
  input = [first, bits];
  k = columns (bits);
  words = zeros (rows (bits), 2 * k);
  tap1 = bitget (c.g1, 1:c.m+1);
  tap2 = bitget (c.g2, 1:c.m+1);
  for t = 1:k
    words(:, 2*t-1) = mod (input(:, t:t+c.m) * tap1', 2);
    words(:, 2*t) = mod (input(:, t:t+c.m) * tap2', 2);
  end
end

function words = encode (M, c)
  none = zeros (rows (M), c.m);
  words = encode_from ([M, none], none, c);
end

function words = bitten (M, c)
  words = encode_from (M, M(:, end-c.m+1:end), c);
end

function P = pattern (text)
  P = double (cat (3, strsplit (text, '/'){1} - '0', strsplit (text, '/'){2} - '0'));
end

function P = patterns (p, kept)
  places = nchoosek (1:2*p, kept);
  flat = zeros (rows (places), 2 * p);
  for i = 1:kept
    flat(sub2ind (size (flat), (1:rows (places))', places(:, i))) = 1;
  end
  P = cat (3, flat(:, 1:p), flat(:, p+1:2*p));
end

function W = sent_weights (P, c)
  % weight of the branch into state n that drops x, at phase t: N x S x 2 x p
  N = rows (P);
  p = columns (P);
  W = zeros (N, c.S, 2, p);
  for t = 1:p
    for x = 1:2
      W(:, :, x, t) = P(:, t, 1) * c.a(:, x)' + P(:, t, 2) * c.b(:, x)';
    end
  end
end

function [d, bad] = free_distance (P, c)
  % least sent weight of a path that leaves state 0, and whether a loop of weight 0 exists
  N = rows (P);
  p = columns (P);
  W = sent_weights (P, c);
  live = true (N, c.S, p);
  do
    old = live;
    for t = p:-1:1
      into = live(:, :, mod (t, p) + 1);
      now = false (N, c.S);
      for x = 1:2
        ok = into & W(:, :, x, t) == 0;
        if (x == 1)
          ok(:, 1) = false;
        end
        half = c.S / 2;
        from = c.before(:, x) + 1;
        now(:, from(1:half)) |= ok(:, 1:half);
        now(:, from(half+1:end)) |= ok(:, half+1:end);
      end
      live(:, :, t) = now;
    end
  until (isequal (old, live))
  far = Inf (N, c.S, p);
  do
    old = far;
    for t = 1:p
      now = far(:, :, t);
      now(:, 1) = Inf;
      next = min (now(:, c.before(:, 1) + 1) + W(:, :, 1, t), now(:, c.before(:, 2) + 1) + W(:, :, 2, t));
      next(:, c.S/2+1) = min (next(:, c.S/2+1), W(:, c.S/2+1, 1, t));
      far(:, :, mod (t, p) + 1) = min (far(:, :, mod (t, p) + 1), next);
    end
  until (isequal (old, far))
  stop = live;
  stop(:, 1, :) = true;
  far(! stop) = Inf;
  d = min (reshape (far, N, []), [], 2);
  bad = any (reshape (live, N, []), 2);
end

function [d, count, ones1] = lightest (P, c)
  % free distance, and the number of detours of that weight with their message ones over all phases
  N = rows (P);
  p = columns (P);
  d = free_distance (P, c);
  top = max (d) + 1;
  W = sent_weights (P, c);
  num = zeros (N, c.S, p, top);
  one = num;
  enter = c.S / 2 + 1;
  for t = 1:p
    for v = 0:2
      num(:, enter, mod (t, p) + 1, v+1) = W(:, enter, 1, t) == v;
    end
  end
  one = num;
  total = zeros (N, top);
  marks = total;
  while (any (num(:)))
    new = zeros (size (num));
    fresh = new;
    for t = 1:p
      for x = 1:2
        from = c.before(:, x) + 1;
        A = reshape (num(:, from, t, :), N, c.S, top);
        B = reshape (one(:, from, t, :), N, c.S, top) + A .* c.bit';
        for v = 0:2
          mask = W(:, :, x, t) == v;
          to = mod (t, p) + 1;
          new(:, :, to, v+1:top) += reshape (A(:, :, 1:top-v) .* mask, N, c.S, 1, top - v);
          fresh(:, :, to, v+1:top) += reshape (B(:, :, 1:top-v) .* mask, N, c.S, 1, top - v);
        end
      end
    end
    total += reshape (sum (new(:, 1, :, :), 3), N, top);
    marks += reshape (sum (fresh(:, 1, :, :), 3), N, top);
    new(:, 1, :, :) = 0;
    fresh(:, 1, :, :) = 0;
    num = new;
    one = fresh;
  end
  at = sub2ind (size (total), (1:N)', d + 1);
  count = total(at);
  ones1 = marks(at);
end

function [total, bad, best, good] = survey (p, kept, c)
  P = patterns (p, kept);
  [d, loop] = free_distance (P, c);
  total = rows (P);
  bad = sum (loop);
  best = max (d(! loop));
  good = P(! loop & d == best, :, :);
end

function yes = inside (P, big)
  % whether each pattern of P lies in at least one pattern of big
  yes = false (rows (P), 1);
  for i = 1:rows (big)
    yes |= all (all (P <= big(i, :, :), 2), 3);
  end
end

function r = multiply (a, b)
  r = 0;
  while (b > 0)
    if (mod (b, 2))
      r = bitxor (r, a);
    end
    a = 2 * a;
    b = floor (b / 2);
  end
end

function n = long (a)
  n = 0;
  while (a > 0)
    a = floor (a / 2);
    n++;
  end
end

function a = common (a, b)
  while (b > 0)
    while (long (a) >= long (b))
      a = bitxor (a, b * 2 ^ (long (a) - long (b)));
    end
    t = a;
    a = b;
    b = t;
  end
end

function s = in_powers (a)
  names = {};
  for i = 0:long (a)-1
    if (bitget (a, i + 1))
      if (i == 0)
        names{end+1} = '1';
      elseif (i == 1)
        names{end+1} = 'X';
      else
        names{end+1} = sprintf ('X^%d', i);
      end
    end
  end
  s = strjoin (names, '+');
end

function found = minors (P)
  g = [5, 7];
  C = zeros (0, 2);
  for r = 1:2
    even = mod (g(r), 2) + 2 * bitget (g(r), 3);
    odd = bitget (g(r), 2);
    if (P(1, 1, r))
      C(end+1, :) = [even, 2 * odd];
    end
    if (P(1, 2, r))
      C(end+1, :) = [odd, even];
    end
  end
  found = [];
  for i = 1:rows (C)-1
    for j = i+1:rows (C)
      found(end+1) = bitxor (multiply (C(i, 1), C(j, 2)), multiply (C(i, 2), C(j, 1)));
    end
  end
end

function out = by_position (c, k, tail)
  out = zeros (1, k);
  w = c.a + c.b;
  for place = 1:k
    now = Inf (c.S, 1);
    now(1) = 0;
    for t = 1:k + tail * c.m
      new = min (now(c.before(:, 1) + 1) + w(:, 1), now(c.before(:, 2) + 1) + w(:, 2));
      if (t == place)
        new(c.bit == 0) = Inf;
      elseif (t > k)
        new(c.bit == 1) = Inf;
      end
      now = new;
    end
    if (tail)
      out(place) = now(1);
    else
      out(place) = min (now);
    end
  end
end

function [count, ones1] = closed (c, K)
  % row k holds the numbers of nonzero tail-biting words of k message bits by weight, and their ones
  top = 2 * K + 1;
  num = zeros (c.S, c.S, top);
  num(:, :, 1) = eye (c.S);
  one = zeros (c.S, c.S, top);
  count = zeros (K, top);
  ones1 = count;
  for k = 1:K
    [num, one] = longer (num, one, c, top);
    for s = 1:c.S
      count(k, :) += reshape (num(s, s, :), 1, top);
      ones1(k, :) += reshape (one(s, s, :), 1, top);
    end
  end
  count(:, 1) -= 1;
end

function [new, fresh] = longer (num, one, c, top)
  new = zeros (size (num));
  fresh = new;
  for x = 1:2
    from = c.before(:, x) + 1;
    A = num(:, from, :);
    B = one(:, from, :) + A .* c.bit';
    for v = 0:2
      mask = (c.a(:, x) + c.b(:, x) == v)';
      new(:, :, v+1:top) += A(:, :, 1:top-v) .* mask;
      fresh(:, :, v+1:top) += B(:, :, 1:top-v) .* mask;
    end
  end
end

function [count, ones1] = ended (c, k)
  top = 2 * (k + c.m) + 1;
  num = zeros (1, c.S, top);
  num(1, 1, 1) = 1;
  one = zeros (1, c.S, top);
  for t = 1:k + c.m
    [num, one] = longer (num, one, c, top);
    if (t > k)
      num(:, c.bit == 1, :) = 0;
      one(:, c.bit == 1, :) = 0;
    end
  end
  count = reshape (num(1, 1, :), 1, top);
  ones1 = reshape (one(1, 1, :), 1, top);
  count(1) -= 1;
end

function [d, words, ones1] = least (count, ones1)
  d = find (count, 1) - 1;
  words = count(d+1);
  ones1 = ones1(d+1);
end

function best = least_closed (c, top)
  % the least weight of a closed path with a message that is not zero, for 1 to top message bits
  w = c.a + c.b;
  D = inf (c.S);
  for s = 2:c.S
    D(s, s) = 0;
  end
  after = c.S / 2 + 1;
  best = zeros (1, top);
  for t = 1:top
    D = min (D(:, c.before(:, 1) + 1) + w(:, 1)', D(:, c.before(:, 2) + 1) + w(:, 2)');
    % a path that has stayed in state 0 so far leaves it at this tick
    D(1, after) = min (D(1, after), w(after, 1));
    best(t) = min (diag (D));
  end
end

function [event, bit] = bound (count, ones1, rate, k, decibels)
  w = 0:numel (count)-1;
  each = erfc (sqrt (2 * w * rate * 10 ^ (decibels / 10)) / sqrt (2)) / 2;
  event = sum (count .* each);
  bit = sum (ones1 .* each) / k;
end

function state = register_after (feedback, m, state, M)
  % states after the rows of M, from the given states, for the recursive encoder
  taps = mod (feedback, 2^m);
  for t = 1:columns (M)
    entering = xor (M(:, t), parity (bitand (state, taps), m));
    state = entering * 2^(m-1) + floor (state / 2);
  end
end

function [now, kept] = one_pass (values, c, now, k)
  % the recursion from the metrics now, where the ticks after k admit only the bit 0
  N = rows (values);
  ticks = columns (values) / 2;
  kept = false (N, c.S, ticks);
  for t = 1:ticks
    y1 = values(:, 2*t-1);
    y2 = values(:, 2*t);
    cost = cell (1, 2);
    for x = 1:2
      cost{x} = now(:, c.before(:, x) + 1) + abs (y1) .* ((y1 < 0) ~= c.a(:, x)') ...
                + abs (y2) .* ((y2 < 0) ~= c.b(:, x)');
    end
    kept(:, :, t) = cost{2} < cost{1};
    now = min (cost{1}, cost{2});
    if (t > k)
      now(:, c.bit == 1) = Inf;
    end
  end
end

function [state, bits] = follow (kept, state, c)
  [N, S, ticks] = size (kept);
  bits = zeros (N, ticks);
  for t = ticks:-1:1
    bits(:, t) = floor (state / (S / 2));
    drop = kept(sub2ind ([N, S, ticks], (1:N)', state + 1, t * ones(N, 1)));
    state = mod (2 * state + drop, S);
  end
end

function v = costs (values, words)
  v = sum (abs (values) .* ((values < 0) ~= (words == 1)), 2);
end

function [best, bits] = exact (values, c)
  N = rows (values);
  best = Inf (N, 1);
  bits = zeros (N, columns (values) / 2);
  for start = 0:c.S-1
    now = Inf (N, c.S);
    now(:, start+1) = 0;
    [now, kept] = one_pass (values, c, now, Inf);
    [~, path] = follow (kept, start * ones (N, 1), c);
    better = now(:, start+1) < best;
    best(better) = now(better, start+1);
    bits(better, :) = path(better, :);
  end
end

function [answer, stop, found, passes] = wrap (values, c, limit)
  % message, pass of the stop with 0 for none, whether a closed path came, and a record of the passes
  N = rows (values);
  now = zeros (N, c.S);
  held = Inf (N, 1);
  answer = zeros (N, columns (values) / 2);
  stop = zeros (N, 1);
  active = true (N, 1);
  passes = {};
  for number = 1:limit
    [now, kept] = one_pass (values, c, now, Inf);
    [~, last] = min (now, [], 2);
    last = last - 1;
    [start, bits] = follow (kept, last, c);
    if (N == 1 && active)
      passes{end+1} = {now, start, last, bits};
    end
    done = active & start == last;
    answer(done, :) = bits(done, :);
    stop(done) = number;
    active &= ! done;
    for s = 0:c.S-1
      [begin, other] = follow (kept, s * ones (N, 1), c);
      price = costs (values, bitten (other, c));
      better = active & begin == s & price < held;
      held(better) = price(better);
      answer(better, :) = other(better, :);
    end
    if (number == limit)
      lost = active & isinf (held);
      answer(lost, :) = bits(lost, :);
    end
  end
  found = stop > 0 | ! isinf (held);
end

function part_example (small)
  head ('One bit in four deleted');
  word = encode ([1, 0, 1, 1], small);
  show ('ended word of 1011', paired (word));
  P = pattern ('10/11');
  keep = repmat (reshape (permute (P, [3, 2, 1]), 1, []), 1, 3) == 1;
  parts = cell (1, 6);
  for t = 1:6
    two = word(2*t-1:2*t);
    parts{t} = digits (two(keep(2*t-1:2*t)));
  end
  show ('sent under 10/11', strjoin (parts, ' '));
  show ('bits sent and bits made', sprintf ('%d %d', sum (keep), numel (word)));
  names = {'11/10', '10/11'};
  long_word = encode_from (repmat ([1, 0], 1, 20), [0, 0], small);
  for i = 1:2
    P = pattern (names{i});
    keep = repmat (reshape (permute (P, [3, 2, 1]), 1, []), 1, 20);
    show (sprintf ('weight sent in 40 ticks of 101010... under %s', names{i}), sprintf ('%d', sum (long_word .* keep)));
  end
end

function part_distances (small, seven)
  head ('Free distances of published patterns');
  both = {small, seven};
  lists = {{'1/1', '10/11', '101/110', '1011/1100', '10111/11000', '101111/110000', '1011111/1100000'}, ...
           {'1/1', '10/11', '101/110', '1000/1111', '10101/11010', '100101/111010', '1000101/1111010'}};
  for i = 1:2
    for j = 1:7
      P = pattern (lists{i}{j});
      p = columns (P);
      kept = sum (P(:));
      [d, a, b] = lightest (P, both{i});
      show (sprintf ('%s rate %d/%d pattern %s, distance, detours, ones, gain', both{i}.name, p, kept, lists{i}{j}), ...
            sprintf ('%d %d %d %.2f', d, a, b, 10 * log10 (p / kept * d)));
    end
  end
  head ('All patterns that send one bit more than the period');
  tops = [7, 6];
  for i = 1:2
    for p = 2:tops(i)
      [total, bad, best] = survey (p, p + 1, both{i});
      show (sprintf ('%s period %d, patterns, catastrophic, best distance', both{i}.name, p), ...
            sprintf ('%d %d %d', total, bad, best));
    end
  end
  [~, bad, best, good] = survey (4, 6, small);
  [~, a] = lightest (good, small);
  show ('5,7 period 4 with six bits kept, catastrophic, best distance, fewest detours', ...
        sprintf ('%d %d %d', bad, best, min (a)));
  head ('The minors of two patterns');
  names = {'10/11', '11/10'};
  for i = 1:2
    found = minors (pattern (names{i}));
    show (sprintf ('minors under %s', names{i}), strjoin (arrayfun (@in_powers, found, 'UniformOutput', false), ', '));
    divisor = 0;
    for f = found
      divisor = common (divisor, f);
    end
    show (sprintf ('their common divisor under %s', names{i}), in_powers (divisor));
  end
end

function part_decoding (small, seven)
  head ('Decoding with deleted positions');
  keep = repmat ([1, 1, 0, 1], 1, 3);
  book = encode (messages (4), small);
  received = (1 - 2 * encode ([1, 0, 1, 1], small)) .* keep;
  received(1) = -received(1);
  start = [0, Inf, Inf, Inf];
  for t = 0:6
    now = start;
    if (t > 0)
      now = one_pass (received(1:2*t), small, start, 4);
    end
    cells = arrayfun (@(v) sprintf ('%g', v), now, 'UniformOutput', false);
    cells(isinf (now)) = {'-'};
    show (sprintf ('metrics of 00 01 10 11 at time %d', t), strjoin (cells, ' '));
  end
  [~, kept] = one_pass (received, small, start, 4);
  [~, bits] = follow (kept, 0, small);
  show ('decoded message', digits (bits(1:4)));
  places = find (keep);
  right = 0;
  M = messages (4);
  for i = places
    y = (1 - 2 * book) .* keep;
    y(:, i) = -y(:, i);
    [~, kept] = one_pass (y, small, repmat (start, 16, 1), 4);
    [~, bits] = follow (kept, zeros (16, 1), small);
    right += sum (all (bits(:, 1:4) == M, 2));
  end
  show ('single errors corrected', sprintf ('%d of %d', right, 16 * numel (places)));
  n = 2 ^ numel (places);
  y = zeros (n, 12);
  y(:, places) = 1 - 2 * messages (numel (places));
  [~, kept] = one_pass (y, small, repmat (start, n, 1), 4);
  [~, bits] = follow (kept, zeros (n, 1), small);
  all_costs = zeros (n, 16);
  for w = 1:16
    all_costs(:, w) = costs (y, repmat (book(w, :), n, 1));
  end
  same = sum (costs (y, encode (bits(:, 1:4), small)) == min (all_costs, [], 2));
  show ('received words decoded to a nearest word', sprintf ('%d of %d', same, n));
  head ('Work for each message bit with 64 states');
  A = zeros (64);
  for x = 1:2
    A(sub2ind ([64, 64], seven.before(:, x) + 1, (1:64)')) += 1;
  end
  for p = 2:7
    arrivals = sum (A ^ p, 1);
    show (sprintf ('rate %d/%d, merged branches, comparisons, punctured branches, comparisons', p, p + 1), ...
          sprintf ('%.1f %.1f 128 64', sum (arrivals) / p, sum (arrivals - 1) / p));
  end
end

function part_families (small, seven)
  head ('Rate-compatible patterns');
  both = {small, seven};
  families = {{'1111/1111', '0111/1111', '0011/1111', '0001/1111'}, {'1111/1111', '0111/1111', '0101/1111', '0001/1111'}};
  for i = 1:2
    nested = 'yes';
    for j = 1:4
      P = pattern (families{i}{j});
      [d, a] = lightest (P, both{i});
      [~, ~, best, good] = survey (4, 9 - j, both{i});
      [~, few] = lightest (good, both{i});
      show (sprintf ('%s family with %d of 8, distance, detours, best of all patterns', both{i}.name, 9 - j), ...
            sprintf ('%d %d %d %d', d, a, best, min (few)));
      if (j > 1 && ! inside (P, last))
        nested = 'no';
      end
      last = P;
    end
    show (sprintf ('%s family is nested', both{i}.name), nested);
  end
  alive = pattern ('11111/11111');
  line = {};
  free = {};
  for kept = 9:-1:6
    P = patterns (5, kept);
    [~, bad] = free_distance (P, seven);
    P = P(! bad, :, :);
    [d, a] = lightest (P, seven);
    mark = 1e6 * d - a;
    reach = inside (P, alive);
    [~, i] = max (mark);
    line{end+1} = sprintf ('%d:%d', d(i), a(i));
    most = max (mark(reach));
    i = find (reach & mark == most, 1);
    free{end+1} = sprintf ('%d:%d', d(i), a(i));
    alive = P(reach & mark == most, :, :);
  end
  show ('171,133 period 5 with 9 to 6 bits kept, best patterns', strjoin (line, ' '));
  show ('171,133 period 5 with 9 to 6 bits kept, nested in the best', strjoin (free, ' '));
  names = {'11111/11101', '11111/01101', '11011/01101', '11010/01101'};
  line = {};
  for j = 1:4
    P = pattern (names{j});
    assert (j == 1 || inside (P, last));
    last = P;
    [d, a] = lightest (P, seven);
    line{end+1} = sprintf ('%d:%d', d, a);
  end
  show ('171,133 period 5 with 9 to 6 bits kept, a nested family without loss', strjoin (line, ' '));
end

function part_ends (small, seven)
  head ('Three ways to end a block');
  both = {small, seven};
  sizes = [9, 32];
  for i = 1:2
    c = both{i};
    k = sizes(i);
    name = sprintf ('%s with %d message bits', c.name, k);
    show (sprintf ('%s, rate with the tail and its price in dB', name), ...
          sprintf ('%.4f %.3f', k / (2 * (k + c.m)), 10 * log10 (1 + c.m / k)));
    show (sprintf ('%s, least weight by place, truncated', name), listed ('%d', by_position (c, k, false)));
    show (sprintf ('%s, least weight by place, with the tail', name), listed ('%d', unique (by_position (c, k, true))));
  end
  head ('Tail-biting words');
  for i = 1:4
    row = double ((1:4) == i);
    show (sprintf ('word of %s', digits (row)), paired (bitten (row, small)));
  end
  show ('start state and word of 1011', sprintf ('11 %s', paired (bitten ([1, 0, 1, 1], small))));
  [count5, ones5] = closed (small, 20);
  [count7, ones7] = closed (seven, 40);
  agree = 0;
  for i = 1:2
    lengths = {2:12, 6:12}{i};
    count = {count5, count7}{i};
    for k = lengths
      w = sum (bitten (messages (k)(2:end, :), both{i}), 2);
      [d, a] = least (count(k, :), count(k, :));
      agree += min (w) == d && sum (w == d) == a;
    end
  end
  show ('lengths at which the enumeration agrees with the closed paths', sprintf ('%d of 18', agree));
  show ('5,7 least distance for 2 to 20 message bits', ...
        listed ('%d', arrayfun (@(k) least (count5(k, :), ones5(k, :)), 2:20)));
  show ('171,133 least distance for 6 to 40 message bits', ...
        listed ('%d', arrayfun (@(k) least (count7(k, :), ones7(k, :)), 6:40)));
  lengthy = least_closed (seven, 640);
  show ('171,133 least distance for 27 to 640 message bits, smallest and largest', ...
        sprintf ('%d %d', min (lengthy(27:end)), max (lengthy(27:end))));
  show ('171,133 lengths from 6 to 40 at which the two searches agree', ...
        sprintf ('%d', sum (lengthy(6:40) == arrayfun (@(k) least (count7(k, :), ones7(k, :)), 6:40))));
  for k = [9, 20]
    [d, a, b] = least (count5(k, :), ones5(k, :));
    show (sprintf ('5,7 with %d message bits, distance, words, ones', k), sprintf ('%d %d %d', d, a, b));
  end
  for k = [24, 25, 26, 32]
    [d, a, b] = least (count7(k, :), ones7(k, :));
    show (sprintf ('171,133 with %d message bits, distance, words, ones', k), sprintf ('%d %d %d', d, a, b));
  end
  for i = 1:2
    [count, ones1] = ended (both{i}, sizes(i));
    [d, a, b] = least (count, ones1);
    show (sprintf ('%s with %d message bits and the tail, distance, words, ones', both{i}.name, sizes(i)), ...
          sprintf ('%d %d %d', d, a, b));
  end
end

function n = circular_counts (feedback, m, M)
  % the number of circular states of every row of M
  n = zeros (rows (M), 1);
  for s = 0:2^m-1
    n += register_after (feedback, m, s * ones (rows (M), 1), M) == s;
  end
end

function part_circular ()
  head ('Circular states of recursive encoders');
  sets = [5, 2; 7, 2; 91, 6; 121, 6];
  for i = 1:4
    state = (0:2^sets(i, 2)-1)';
    first = state;
    fails = [];
    for k = 1:200
      state = register_after (sets(i, 1), sets(i, 2), state, zeros (numel (state), 1));
      if (sum (state == first) > 1)
        fails(end+1) = k;
      end
    end
    show (sprintf ('feedback %o, lengths up to 200 that fail and the first', sets(i, 1)), ...
          sprintf ('%d %d', numel (fails), fails(1)));
  end
  cases = [5, 4; 7, 3; 7, 4];
  for i = 1:3
    n = circular_counts (cases(i, 1), 2, messages (cases(i, 2)));
    show (sprintf ('feedback %o, %d message bits, messages with a circular state, states each', cases(i, 1), cases(i, 2)), ...
          sprintf ('%d of %d, %d', sum (n > 0), numel (n), min (n(n > 0))));
  end
  u = [1, 0, 1, 1];
  s = 0:3;
  loop = s(arrayfun (@(x) register_after (7, 2, x, u) == x, s));
  show ('feedback 7, message 1011, state reached from 00, circular state', ...
        sprintf ('%s %s', dec2bin (register_after (7, 2, 0, u), 2), dec2bin (loop(1), 2)));
end

function part_wrap (small)
  head ('Decoding tail-biting words');
  M = messages (5);
  book = bitten (M, small);
  y = 1 - 2 * messages (10);
  nearest = Inf (1024, 1);
  for w = 1:32
    nearest = min (nearest, costs (y, repmat (book(w, :), 1024, 1)));
  end
  show ('exact decoder finds a nearest word, 5 message bits', sprintf ('%d of 1024', sum (exact (y, small) == nearest)));
  [answer, stop, found] = wrap (y, small, 4);
  same = costs (y, bitten (answer, small)) == nearest;
  for number = [1, 2, 3, 4, 0]
    name = 'wrap-around does not stop';
    if (number > 0)
      name = sprintf ('wrap-around stops after pass %d', number);
    end
    here = stop == number;
    show (sprintf ('%s, nearest, farther, no closed path', name), ...
          sprintf ('%d %d %d', sum (here & found & same), sum (here & found & ! same), sum (here & ! found)));
  end
  y = 1 - 2 * [0, 1, 0, 1, 0, 1, 1, 0, 1, 1];
  [best, bits] = exact (y, small);
  show ('exact answer to the bad word', sprintf ('%s %d %s', digits (bits), best, paired (bitten (bits, small))));
  show ('words as near as that', sprintf ('%d', sum (costs (repmat (y, 32, 1), book) == best)));
  [answer, ~, ~, passes] = wrap (y, small, 4);
  for i = 1:numel (passes)
    one = passes{i};
    show (sprintf ('pass %d, metrics, start and end of the best path, its bits', i), ...
          sprintf ('%s, %s %s, %s', listed ('%d', one{1}), dec2bin (one{2}, 2), dec2bin (one{3}, 2), digits (one{4})));
  end
  word = bitten (answer, small);
  show ('wrap-around answer to the bad word', sprintf ('%s %d %s', digits (answer), costs (y, word), paired (word)));
  M = messages (9);
  right = 0;
  stops = 0;
  pairs = nchoosek (1:18, 2);
  for i = 1:rows (pairs)
    y = 1 - 2 * bitten (M, small);
    y(:, pairs(i, :)) = -y(:, pairs(i, :));
    [answer, stop] = wrap (y, small, 4);
    right += sum (all (answer == M, 2));
    stops += sum (stop > 0);
  end
  show ('9 message bits and two errors, right, stopped', sprintf ('%d %d of %d', right, stops, rows (pairs) * 512));
end

function part_simulation (small, seven)
  head ('Simulated links');
  files = {'small.txt', 'seven.txt'};
  both = {small, seven};
  sizes = [9, 32];
  for i = 1:2
    c = both{i};
    k = sizes(i);
    [tailed, tailed_ones] = ended (c, k);
    [ring, ring_ones] = closed (c, k);
    ring = ring(k, :);
    ring_ones = ring_ones(k, :);
    lines = strsplit (strtrim (fileread (data_file (files{i}))), "\n");
    for j = 2:numel (lines)
      row = sscanf (lines{j}, '%f')';
      db = row(1);
      words = row(2);
      n = row(3:end);
      label = sprintf ('%s at %d dB', c.name, db);
      wrong = n(1:3:10);
      show (sprintf ('%s, message errors, cut, tail, exact, wrap', label), listed ('%.2e', wrong / words));
      share = wrong(2:3) / words;
      show (sprintf ('%s, half intervals of tail and exact', label), ...
            listed ('%.1e', 1.96 * sqrt (share .* (1 - share) / words)));
      show (sprintf ('%s, bit errors, cut, tail, exact, wrap', label), listed ('%.2e', n(2:3:11) / (words * k)));
      [e1, b1] = bound (tailed, tailed_ones, k / (2 * (k + c.m)), k, db);
      [e2, b2] = bound (ring, ring_ones, 1 / 2, k, db);
      show (sprintf ('%s, message bounds of tail and tail-biting', label), sprintf ('%.2e %.2e', e1, e2));
      show (sprintf ('%s, bit bounds of tail and tail-biting', label), sprintf ('%.2e %.2e', b1, b2));
      passes = sum ((1:4) .* n(13:16)) + 4 * n(17);
      show (sprintf ('%s, percent stopped after pass 1, not stopped, mean passes', label), ...
            sprintf ('%.1f %.1f %.2f', 100 * n(13) / words, 100 * n(17) / words, passes / words));
      show (sprintf ('%s, wrap answers unlike the exact one per million, after pass 1', label), ...
            sprintf ('%.0f %d', 1e6 * n(18) / words, n(19)));
    end
  end
end

function main ()
  global STATED USED
  read_stated ();
  small = code (5, 7, 2, '5,7');
  seven = code (121, 91, 6, '171,133');
  part_example (small);
  part_distances (small, seven);
  part_decoding (small, seven);
  part_families (small, seven);
  part_ends (small, seven);
  part_circular ();
  part_wrap (small);
  part_simulation (small, seven);
  unused = setdiff (keys (STATED), USED);
  if (! isempty (unused))
    printf ('stated but never computed: %s\n', strjoin (unused, ', '));
    exit (1);
  end
  printf ('All chapter 84 numbers reproduced.\n');
end

main ();
