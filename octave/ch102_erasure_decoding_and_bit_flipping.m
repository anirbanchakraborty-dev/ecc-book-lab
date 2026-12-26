% Reproduce the numbers in chapter 102 of Error Correction Coding, "Erasure Decoding and Bit Flipping".
%
% It prints the same lines as python/ch102_erasure_decoding_and_bit_flipping.py and stops with an error
% at the first difference from the chapter. The stated values are read from the CHAPTER block of that
% script, and everything beside them is computed here, on whole tables of words at once: all missing
% bits that some check can fill are filled in the same step, the bits that the equations leave open
% are found from the code words, and the decoders run on all error patterns side by side. The
% simulated counts are read from data/ch102. It needs GNU Octave 7 or later and no packages.
%
%   octave --no-window-system --norc --quiet octave/ch102_erasure_decoding_and_bit_flipping.m

1;

function check (label, value)
  persistent chapter
  if (isempty (chapter))
    here = fileparts (mfilename ('fullpath'));
    text = fileread (fullfile (here, '..', 'python', 'ch102_erasure_decoding_and_bit_flipping.py'));
    pairs = regexp (text, '^    "([^"\n]+)": "([^"\n]*)",$', 'tokens', 'lineanchors');
    chapter = containers.Map ();
    for i = 1:numel (pairs)
      chapter(pairs{i}{1}) = pairs{i}{2};
    end
  end
  stated = chapter(label);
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

function s = listed (values, form = '%.0f')
  s = strjoin (arrayfun (@(v) sprintf (form, v + 0), values(:).', 'UniformOutput', false), ' ');
end

function s = listing (X)
  % The columns of X as sets of bit numbers.
  s = strjoin (arrayfun (@(c) ['{' strrep(listed (find (X(:, c))), ' ', ',') '}'], 1:columns (X), 'UniformOutput', false), ' ');
end

function out = records (folder, name)
  here = fileparts (mfilename ('fullpath'));
  out = dlmread (fullfile (here, '..', 'data', folder, [name '.txt']), ' ', 1, 0);
end

function H = block_rows (orders, row_weight)
  [blocks, n] = size (orders);
  each = n / row_weight;
  H = zeros (blocks * each, n);
  for b = 1:blocks
    H(sub2ind (size (H), (b - 1) * each + floor (orders(b, :) / row_weight) + 1, 1:n)) = 1;
  end
end

function H = recorded (entry, n, row_weight)
  H = block_rows ([0:n - 1; entry(end - 2 * n + 1:end - n); entry(end - n + 1:end)], row_weight);
end

function r = rank2 (H)
  R = logical (H);
  r = 0;
  for j = 1:columns (R)
    p = find (R(r + 1:end, j), 1);
    if (isempty (p))
      continue
    end
    r += 1;
    R([r, r + p - 1], :) = R([r + p - 1, r], :);
    others = r + find (R(r + 1:end, j));
    R(others, :) = xor (R(others, :), repmat (R(r, :), numel (others), 1));
    if (r == rows (R))
      break
    end
  end
end

function v = fours (H)
  A = triu (H.' * H, 1);
  v = sum (A(:) .* (A(:) - 1)) / 2;
end

function H = lines_of (n, steps)
  H = zeros (n);
  for i = 0:n - 1
    H(i + 1, mod (i + steps, n) + 1) = 1;
  end
end

function H = pairs_and_matchings ()
  pairs = nchoosek (1:6, 2);
  chosen = nchoosek (1:15, 3);
  H = [];
  for i = 1:rows (chosen)
    if (numel (unique (pairs(chosen(i, :), :))) == 6)
      H(end + 1, chosen(i, :)) = 1;
    end
  end
end

function H = matrix_of (name)
  switch (name)
    case 'four checks'
      H = [1 1 1 0 0 0; 1 0 0 1 1 0; 0 1 0 1 0 1; 0 0 1 0 1 1];
    case '(7, 4)'
      H = [1 0 1 1 1 0 0; 1 1 0 1 0 1 0; 0 1 1 1 0 0 1];
    case 'seven lines'
      H = lines_of (7, [0, 1, 3]);
    case '(8, 4)'
      H = [1 1 1 1 1 1 1 1; 0 0 0 0 1 1 1 1; 0 0 1 1 0 0 1 1; 0 1 0 1 0 1 0 1];
    case 'pairs and matchings'
      H = pairs_and_matchings ();
    case 'length 20'
      H = recorded (records ('ch101', 'small'), 20, 4);
    case 'thirteen lines'
      H = lines_of (13, [0, 1, 3, 9]);
  end
end

function P = subsets (n)
  % Column v + 1 holds the binary digits of v, the lowest first.
  P = mod (floor ((0:2 ^ n - 1) ./ 2 .^ (0:n - 1).'), 2);
end

function X = patterns (n, size_)
  C = nchoosek (1:n, size_);
  if (size_ == 1)
    C = (1:n).';
  end
  X = zeros (n, rows (C));
  X(sub2ind (size (X), C(:), repmat ((1:rows (C)).', size_, 1))) = 1;
end

function W = words (H)
  P = subsets (columns (H));
  W = P(:, all (mod (H * P, 2) == 0, 1));
end

function yes = is_stopping (H, X)
  yes = all (H * X != 1, 1);
end

function X = peel (H, X)
  % Every missing bit that some check sees alone is filled in at once.
  do
    fill = X & (H.' * (H * X == 1) > 0);
    X = double (X & ! fill);
  until (! any (fill(:)))
end

function [steps, left] = peel_in_order (H, missing)
  steps = zeros (0, 2);
  left = missing;
  while (true)
    i = find (H * left == 1, 1);
    if (isempty (i))
      return
    end
    j = find (H(i, :).' & left);
    left(j) = 0;
    steps(end + 1, :) = [i, j];
  end
end

function v = two_ends (H)
  % The smallest and the largest set at which some order can stop, for all sets, by size.
  n = columns (H);
  P = subsets (n);
  size_ = sum (P, 1);
  low = high = 0:2 ^ n - 1;
  moves = H * P == 1;
  free = any (moves, 1);
  low(free) = Inf;
  high(free) = -1;
  for s = 1:n
    for i = 1:rows (H)
      at = find (size_ == s & moves(i, :));
      bit = 2 .^ (0:n - 1) * (H(i, :).' .* P(:, at));
      low(at) = min (low(at), low(at - bit));
      high(at) = max (high(at), high(at - bit));
    end
  end
  v = sum (low != high);
end

function inside = largest_inside (H)
  n = columns (H);
  v = 0:2 ^ n - 1;
  inside = zeros (size (v));
  for s = find (is_stopping (H, subsets (n))) - 1
    holds = bitand (v, s) == s;
    inside(holds) = bitor (inside(holds), s);
  end
end

function open_ = unsolved (H, X)
  % A missing bit stays open when a code word inside the missing bits has a one there.
  W = words (H);
  open_ = zeros (size (X));
  for c = 1:columns (W)
    open_ |= W(:, c) & all (X >= W(:, c), 1);
  end
end

function X = flip_step (H, X, most)
  U = H.' * mod (H * X, 2);
  turn = 2 * U > sum (H, 1).';
  if (most)
    turn &= U == max (U .* turn, [], 1);
  end
  X = double (xor (X, turn));
end

function X = serial_step (H, X)
  U = H.' * mod (H * X, 2);
  [u, j] = max (U .* (2 * U > sum (H, 1).'), [], 1);
  at = find (u > 0);
  places = sub2ind (size (X), j(at), at);
  X(places) = 1 - X(places);
end

function [X, seen] = pass (H, Y, thresholds, limit)
  % Gallager's decoder on all columns of Y. One row of the message tables for each edge.
  [i, j] = find (H);
  edges = numel (i);
  in_check = sparse (i, 1:edges, 1, rows (H), edges);
  in_bit = sparse (j, 1:edges, 1, columns (H), edges);
  degree = sum (H, 1).';
  own = Y(j, :);
  sent = own;
  X = Y;
  seen = {X};
  for r = 1:limit
    busy = any (mod (H * X, 2), 1);
    if (! any (busy))
      break
    end
    back = mod (in_check.' * (in_check * sent) - sent, 2);
    decision = 2 * (in_bit * back) > degree;
    X(:, busy) = decision(:, busy);
    against = back != own;
    others = in_bit.' * (in_bit * against) - against;
    sent = double (xor (own, others >= thresholds(min (r, end))));
    seen{end + 1} = X;
  end
end

function [X, seen] = run (name, H, X)
  if (name == 'A')
    [X, seen] = pass (H, X, 2, 50);
    return
  end
  seen = {X};
  for r = 1:50
    switch (name)
      case 'F'
        next = flip_step (H, X, false);
      case 'M'
        next = flip_step (H, X, true);
      case 'S'
        next = serial_step (H, X);
    end
    if (isequal (next, X))
      break
    end
    X = next;
    seen{end + 1} = X;
  end
end

function k = outcome (H, X)
  % 1 right, 2 a wrong code word, 3 no code word.
  k = 3 - 2 * ! any (X, 1) - (any (X, 1) & ! any (mod (H * X, 2), 1));
end

function q = misled (x, row_weight)
  q = (1 - (1 - 2 * x) ^ (row_weight - 1)) / 2;
end

function v = at_least (b, n, q)
  i = b:n;
  v = sum (arrayfun (@(t) nchoosek (n, t), i) .* q .^ i .* (1 - q) .^ (n - i));
end

function v = step (x, p, wc, wr, b)
  q = misled (x, wr);
  v = p * (1 - at_least (b, wc - 1, 1 - q)) + (1 - p) * at_least (b, wc - 1, q);
end

function b = best_threshold (x, p, wc, wr)
  q = misled (x, wr);
  tried = floor (wc / 2):wc - 2;
  b = [tried(((1 - q) / q) .^ (2 * tried - wc + 1) >= (1 - p) / p), wc - 1](1);
end

function [thresholds, shares] = schedule (p, wc, wr, rounds_)
  shares = p;
  thresholds = [];
  for r = 1:rounds_
    if (shares(end) > 1e-12)
      b = best_threshold (shares(end), p, wc, wr);
      shares(end + 1) = step (shares(end), p, wc, wr, b);
    else
      shares(end + 1) = shares(end);
    end
    thresholds(r) = b;
  end
  thresholds = thresholds(1:max ([1, 1 + find(diff (thresholds), 1, 'last')]));
end

function [low, high] = wilson (k, n)
  z = 1.96;
  p = k / n;
  centre = (p + z * z / (2 * n)) / (1 + z * z / n);
  half = z * sqrt (p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n);
  low = centre - half;
  high = centre + half;
end

function h = paired_half (more, fewer, n)
  h = 1.96 * sqrt (more + fewer - (more - fewer) ^ 2 / n) / n;
end

function s = rate (k, n)
  [low, high] = wilson (k, n);
  s = sprintf ('%.5f (%.5f to %.5f)', k / n, max (low, 0), high);
end

function s = bit_rate (bits, squares, n, len)
  half = 1.96 * sqrt ((squares - bits * bits / n) / n / n) / len;
  s = sprintf ('%.2e +- %.1e', bits / n / len, half);
end

function out = codes ()
  out = {'four checks', '(7, 4)', 'seven lines', '(8, 4)', 'pairs and matchings'};
end

function s = text_of (x)
  s = char (x(:).' + '0');
end

function opening ()
  head ('Filling in');
  H = matrix_of ('four checks');
  sent = [1 1 0 0 1 1].';
  missing = [1 1 0 0 1 0].';
  steps = peel_in_order (H, missing);
  letters = 'ABCD';
  check ('bits 1, 2, 5 missing, steps', strjoin (arrayfun (@(r) sprintf ('%s%d', letters(steps(r, 1)), steps(r, 2)), ...
                                                           1:rows (steps), 'UniformOutput', false), ' '));
  known = sent .* ! missing;
  values = [];
  for r = 1:rows (steps)
    values(r) = mod (H(steps(r, 1), :) * known, 2);
    known(steps(r, 2)) = values(r);
  end
  check ('values filled in', listed (values));
  check ('word at the end', text_of (known));
  missing = [1 1 0 1 0 0].';
  [steps, left] = peel_in_order (H, missing);
  check ('bits 1, 2, 4 missing, steps and rest', sprintf ('%d %s', rows (steps), listing (left)));
  check ('missing bits seen by A, B, C, D', listed (H * missing));
  W = words (H);
  fits = flipud (sortrows (W(:, all (W == sent | missing, 1)).'));
  check ('code words that fit', strjoin (cellstr (char (fits + '0')).', ' '));
  for name = codes ()
    G = matrix_of (name{1});
    check ([name{1} ', erased sets, sets with two ends'], sprintf ('%d %d', 2 ^ columns (G), two_ends (G)));
  end
end

function stopping ()
  head ('Stopping sets');
  for name = codes ()
    H = matrix_of (name{1});
    n = columns (H);
    P = subsets (n);
    sizes = sum (P(:, is_stopping (H, P)), 1);
    sizes = sizes(sizes > 0);
    w = sum (words (H), 1);
    check ([name{1} ', stopping sets, smallest size, of that size, distance'], ...
           listed ([numel(sizes), min(sizes), sum(sizes == min (sizes)), min(w(w > 0))]));
    rest = 2 .^ (0:n - 1) * peel (H, P);
    check ([name{1} ', sets whose rest is not the largest stopping set'], listed (sum (rest != largest_inside (H))));
  end
  H = matrix_of ('four checks');
  P = subsets (6);
  check ('four checks, stopping sets of size 3', listing (P(:, is_stopping (H, P) & sum (P, 1) == 3)));
  H = matrix_of ('length 20');
  check ('length 20, stopping sets of size 1 to 4', listed (arrayfun (@(s) sum (is_stopping (H, patterns (20, s))), 1:4)));
  check ('length 20, code words of weight 1 to 4', ...
         listed (arrayfun (@(s) sum (all (mod (H * patterns (20, s), 2) == 0, 1)), 1:4)));
end

function equations ()
  head ('Equations and peeling on the (8, 4) code');
  H = matrix_of ('(8, 4)');
  P = subsets (8);
  size_ = sum (P, 1);
  W = words (H);
  W = W(:, any (W, 1));
  check ('words of the code that are not orthogonal to a row', listed (sum (sum (mod (H * W, 2)))));
  three = P(:, is_stopping (H, P) & size_ == 3);
  check ('stopping sets of size 3', listing (three));
  check ('missing 2, 3, 4 as seen by the four rows', listed (H * [0 1 1 1 0 0 0 0].'));
  all_words = words (H);
  check ('code words that fit 0???0110', text_of (all_words(:, all (all_words([1, 5:8], :) == [0 0 1 1 0].', 1))));
  more = [H; 1 1 1 1 0 0 0 0; 1 1 0 0 1 1 0 0];
  check ('sums of rows added', listed ([isequal(more(5, :), mod (H(1, :) + H(2, :), 2)), isequal(more(6, :), mod (H(1, :) + H(3, :), 2))]));
  by_size = @(done) listed (accumarray (size_.' + 1, double (done(:))));
  check ('erased sets of 0 to 8 bits', by_size (true (1, 256)));
  check ('filled in with four rows', by_size (! any (peel (H, P), 1)));
  check ('filled in with six rows', by_size (! any (peel (more, P), 1)));
  check ('solved by the equations', by_size (! any (unsolved (H, P), 1)));
  extra = W(:, ! ismember (W.', H, 'rows'));
  helps = extra.' * three == 1;
  check ('ways of adding 1, those without a stopping set of size 3', listed ([rows(helps), sum(all (helps, 2))]));
  C = nchoosek (1:rows (helps), 2);
  check ('ways of adding 2, those without a stopping set of size 3', listed ([rows(C), sum(all (helps(C(:, 1), :) | helps(C(:, 2), :), 2))]));
end

function distances ()
  head ('Every matrix of three rows and five columns');
  v = (0:2 ^ 15 - 1).';
  R = [mod(v, 32), mod(floor (v / 32), 32), floor(v / 1024)];
  span = zeros (numel (v), 7);
  for c = 1:7
    span(:, c) = bitxor (bitxor (R(:, 1) * bitand (c, 1), R(:, 2) * (bitand (c, 2) > 0)), R(:, 3) * (c > 3));
  end
  seen = subsets (5).' * subsets (5);
  size_ = sum (subsets (5), 1);
  d = s = whole = Inf (numel (v), 1);
  for x = 31:-1:1
    code = stop = all_ = true (size (v));
    for c = 1:3
      k = seen(R(:, c) + 1, x + 1);
      code &= mod (k, 2) == 0;
      stop &= k != 1;
    end
    for c = 1:7
      all_ &= seen(span(:, c) + 1, x + 1) != 1;
    end
    d(code) = min (d(code), size_(x + 1));
    s(stop) = min (s(stop), size_(x + 1));
    whole(all_) = min (whole(all_), size_(x + 1));
  end
  check ('matrices', listed (numel (v)));
  check ('smallest stopping set above the distance, below it', listed ([sum(s > d), sum(s < d)]));
  check ('different at a distance of at most 3', listed (sum (s != d & d <= 3)));
  check ('different once every sum of rows is a row', listed (sum (whole != d)));
end

function erasure_runs ()
  head ('Peeling against solving, the (3, 6) matrix of length 1008');
  for v = records ('ch102', 'erasure').'
    n = v(2);
    tag = sprintf ('0.%d erased', v(1));
    check ([tag ', words left'], listed (v(3:4)));
    check ([tag ', word rates'], [rate(v(3), n) ', ' rate(v(4), n)]);
    check ([tag ', only peeling fails, share'], sprintf ('%.4f +- %.4f', (v(3) - v(4)) / n, paired_half (v(3) - v(4), 0, n)));
    check ([tag ', bit rates'], [bit_rate(v(5), v(6), n, 1008) ', ' bit_rate(v(7), v(8), n, 1008)]);
  end
end

function out = one_round ()
  out = {'four checks', 1; 'seven lines', 1; 'pairs and matchings', 1; 'length 20', 1; 'thirteen lines', 2};
end

function flipping ()
  head ('One wrong bit, by hand');
  H = matrix_of ('four checks');
  got = [1 1 0 1 1 1].';
  odd = mod (H * got, 2);
  letters = 'ABCD';
  check ('odd checks of 110111', strjoin (num2cell (letters(odd == 1)), ' '));
  check ('odd checks at each bit', listed (H.' * odd));
  check ('word after one round', text_of (flip_step (H, got, false)));
  head ('One round corrects');
  cases = one_round ();
  for c = 1:rows (cases)
    H = matrix_of (cases{c, 1});
    X = [];
    for s = 1:cases{c, 2}
      X = [X, patterns(columns (H), s)];
    end
    check ([cases{c, 1} ', patterns, corrected in one round, by M, by S'], ...
           listed ([columns(X), sum(! any (flip_step (H, X, false), 1)), sum(! any (run ('M', H, X), 1)), sum(! any (run ('S', H, X), 1))]));
  end
end

function wrong ()
  head ('When flipping goes wrong');
  H = matrix_of ('pairs and matchings');
  start = zeros (15, 1);
  start(1:2) = 1;
  for name = 'FMSA'
    [~, seen] = run (name, H, start);
    check (sprintf ('pairs and matchings, bits 1 and 2 wrong, %s', name), listing ([seen{1:min (6, end)}]));
  end
  [~, seen] = run ('S', H, start);
  check ('odd checks after each step of S', listed (sum (mod (H * [seen{:}], 2), 1)));
  G = matrix_of ('(7, 4)');
  one = eye (7);
  for j = [1, 4]
    [~, seen] = run ('F', G, one(:, j));
    check (sprintf ('(7, 4), bit %d wrong, F', j), listing ([seen{1:min (5, end)}]));
  end
  check ('(7, 4), one wrong bit, corrected by F, M, S', listed (arrayfun (@(name) sum (! any (run (name, G, one), 1)), 'FMS')));
  for s = 2:3
    for name = 'FMSA'
      k = outcome (H, run (name, H, patterns (15, s)));
      check (sprintf ('%d wrong bits, %s, right, wrong code word, no code word', s, name), listed ([sum(k == 1), sum(k == 2), sum(k == 3)]));
    end
  end
  X = [patterns(15, 1), patterns(15, 2)];
  [~, seen] = run ('S', H, [X, patterns(15, 3)]);
  rises = 0;
  for r = 2:numel (seen)
    moved = any (seen{r} != seen{r - 1}, 1);
    rises += sum (moved & sum (mod (H * seen{r}, 2), 1) >= sum (mod (H * seen{r - 1}, 2), 1));
  end
  check ('steps of S that do not lower the number of odd checks', listed (rises));
  W = words (H);
  differ = 0;
  for name = 'FMSA'
    plain = run (name, H, X);
    for c = 1:columns (W)
      differ += sum (any (run (name, H, double (xor (X, W(:, c)))) != xor (plain, W(:, c)), 1));
    end
  end
  check ('code words, patterns, results that depend on the word sent', listed ([columns(W), columns(X), differ]));
end

function thresholds ()
  head ('How many checks must agree');
  worse = tried = 0;
  for wc = 3:8
    for wr = [wc + 1, 2 * wc]
      for p = [0.001, 0.01, 0.03, 0.1, 0.3]
        for x = [p, p / 3, p / 50]
          values = arrayfun (@(b) step (x, p, wc, wr, b), 0:wc - 1);
          worse += values(best_threshold (x, p, wc, wr) + 1) > min (values) * (1 + 1e-9);
          tried += 1;
        end
      end
    end
  end
  check ('cases, cases where another threshold does better', listed ([tried, worse]));
  p = 0.1;
  E = subsets (5);
  against = E(1, :) + mod (E(2, :) + E(3, :), 2) + mod (E(4, :) + E(5, :), 2) >= 2;
  share = sum (prod (E * p + (1 - E) * (1 - p), 1)(against));
  check ('weights 3 and 3, p 0.1, wrong after one round, by the 32 cases, by the formula', sprintf ('%.6f %.6f', share, step (p, p, 3, 3, 2)));
  check ('weights 3 and 6, p 0.03, misled, wrong after one round', sprintf ('%.4f %.5f', misled (0.03, 6), step (0.03, 0.03, 3, 6, 2)));
  check ('the factor for small shares, 2 x 5 x 0.03', sprintf ('%.4f', step (1e-6, 0.03, 3, 6, 2) / 1e-6));
  for p = [0.02, 0.025, 0.03, 0.035, 0.04]
    check (sprintf ('weights 5 and 10, p %.3f, thresholds', p), listed (schedule (p, 5, 10, 50)));
  end
end

function v = only (joint, a, b)
  mask = 0:31;
  v = sum (joint(3:34)(bitand (mask, 2 ^ (find ('FMSAB' == a) - 1)) > 0 & bitand (mask, 2 ^ (find ('FMSAB' == b) - 1)) == 0));
end

function noise_runs ()
  head ('Five decoders, the same errors');
  noise = records ('ch102', 'noise');
  joint = records ('ch102', 'joint');
  lens = [0, 0, 1008, 0, 1000];
  unclear = {};
  for r = 1:rows (noise)
    wc = noise(r, 1);
    n = noise(r, 3);
    each = reshape (noise(r, 4:33), 6, 5);
    tag = sprintf ('(%d, %d), 0.%03d', wc, 2 * wc, noise(r, 2));
    check ([tag ', wrong words F M S A B'], listed (each(1, :)));
    check ([tag ', bit rates F M S A B'], strjoin (arrayfun (@(c) bit_rate (each(3, c), each(4, c), n, lens(wc)), 1:5, 'UniformOutput', false), ', '));
    for pair = nchoosek ('FMSAB', 2).'
      more = only (joint(r, :), pair(1), pair(2));
      fewer = only (joint(r, :), pair(2), pair(1));
      if (abs (more - fewer) / n <= paired_half (more, fewer, n))
        unclear{end + 1} = [tag ' ' pair.'];
      end
    end
  end
  check ('undetected errors at all points', listed (sum (sum (noise(:, 5:6:33)))));
  check ('pairs whose interval holds zero', strjoin (unclear, '; '));
  chosen = {3, {'MA', 'SA', 'MS'}; 5, {'MB', 'MS', 'AB'}};
  for c = 1:2
    wc = chosen{c, 1};
    line = joint(joint(:, 1) == wc & joint(:, 2) == 30, :);
    for pair = chosen{c, 2}
      a = pair{1}(1);
      b = pair{1}(2);
      more = only (line, a, b);
      fewer = only (line, b, a);
      check (sprintf ('(%d, %d), 0.030, only %s wrong, only %s wrong, difference', wc, 2 * wc, a, b), ...
             sprintf ('%d %d %.4f +- %.4f', more, fewer, (more - fewer) / 200000, paired_half (more, fewer, 200000)));
    end
  end
  for wc = [3, 5]
    each = reshape (noise(noise(:, 1) == wc & noise(:, 2) == 30, 4:33), 6, 5);
    tag = sprintf ('(%d, %d), 0.030, ', wc, 2 * wc);
    check ([tag 'wrong bits in a wrong word F M S A B'], listed (each(3, :) ./ each(1, :), '%.1f'));
    check ([tag 'wrong words that had stopped F M S A B'], listed (each(6, :)));
    check ([tag 'mean number of rounds F M S A B'], listed (each(5, :) / 200000, '%.2f'));
  end
end

function gates ()
  head ('Gates for every edge');
  large = records ('ch101', 'large');
  orders = reshape (records ('ch102', 'matrix')(2:4001), 1000, 4).';
  big = {recorded(large(3, :)(1:find (large(3, :), 1, 'last')), 1008, 6), block_rows([0:999; orders], 10)};
  for c = 1:2
    H = big{c};
    [m, n] = size (H);
    edges = sum (H(:));
    wr = sum (H(1, :));
    tag = sprintf ('(%d, %d)', sum (H(:, 1)), wr);
    check ([tag ', bits, checks, edges, rank, cycles of length 4'], listed ([n, m, edges, rank2(H), fours(H)]));
    check ([tag ', message wires with 1 bit, with 6 bits'], listed ([2, 12] * edges));
    check ([tag ', flipping, XOR gates in the checks, at the bits'], listed ([edges - m, n]));
    check ([tag ', passing, XOR gates in the check nodes, in the test of the decision'], listed ([2 * edges - m, edges - m]));
  end
  [m, n] = size (big{1});
  check ('(3, 6), erased share at which capacity is the rate', sprintf ('%.4f', rank2 (big{1}) / n));
  check ('(3, 6), majority gates flipping, passing', listed ([n, 4 * n]));
  check ('(3, 6), flip-flops flipping, passing', listed ([n, n + sum(big{1}(:))]));
  edges = sum (big{1}(:));
  check ('(3, 6), XOR gates in all, flipping, passing', listed ([edges - m + n, 3 * edges - 2 * m]));
  check ('(3, 6), signals between the nodes, flipping', listed (sum (size (big{1}))));
  check ('OR tree over 1008 bits, gates, levels',listed ([n - 1, ceil(log2 (n))]));
  E = subsets (3);
  rule = xor (E(1, :), sum (E(2:3, :) != E(1, :), 1) >= 2);
  check ('majority of three against the rule of algorithm A, cases that differ', listed (sum ((sum (E, 1) >= 2) != rule)));
end

function examples ()
  head ('Worked examples');
  H = matrix_of ('length 20');
  missing = [ones(8, 1); zeros(12, 1)];
  [steps, left] = peel_in_order (H, missing);
  check ('length 20, bits 0 to 7 missing, steps row:bit', ...
         strjoin (arrayfun (@(r) sprintf ('%d:%d', steps(r, 1), steps(r, 2) - 1), 1:rows (steps), 'UniformOutput', false), ' '));
  check ('length 20, bits 0 to 7 missing, rest', listed (find (left) - 1));
  P = subsets (8);
  inside = P(:, all (mod (H(:, 1:8) * P, 2) == 0, 1));
  check ('length 20, the rest is a code word, bits the equations leave open', ...
         [listed(! any (mod (H * left, 2))) ' ' listed(find (any (inside, 2)) - 1)]);
  [~, shares] = schedule (0.03, 5, 10, 4);
  for r = 1:4
    x = shares(r);
    q = misled (x, 10);
    check (sprintf ('weights 5 and 10, p 0.03, round %d, share, misled, odds, their square, b, next share', r), ...
           sprintf ('%.5f %.4f %.3f %.2f %d %.5f', x, q, (1 - q) / q, ((1 - q) / q) ^ 2, best_threshold (x, 0.03, 5, 10), shares(r + 1)));
  end
  check ('odds that a received bit is right at 0.03', sprintf ('%.2f', 0.97 / 0.03));
  H = matrix_of ('pairs and matchings');
  X = patterns (15, 3);
  bad = X(:, find (outcome (H, run ('S', H, X)) == 2, 1));
  [~, seen] = run ('S', H, bad);
  check ('three wrong bits that S turns into a wrong code word', listing ([seen{:}]));
  check ('odd checks on the way', listed (sum (mod (H * [seen{:}], 2), 1)));
  names = {'right', 'word', 'none'};
  check ('the same by F, M, A', strjoin (names(arrayfun (@(name) outcome (H, run (name, H, bad)), 'FMA')), ' '));
  joint = records ('ch102', 'joint');
  line = joint(joint(:, 1) == 3 & joint(:, 2) == 30, :);
  more = only (line, 'M', 'A');
  fewer = only (line, 'A', 'M');
  both = sum (line(3:34)(bitand (0:31, 10) == 10));
  check ('(3, 6), 0.030, M and A, both wrong, sum and difference of the two counts', listed ([both, more + fewer, more - fewer]));
  head ('Exercises');
  H = matrix_of ('four checks');
  check ('four checks, pairs of missing bits, filled in', listed ([15, sum(! any (peel (H, patterns (6, 2)), 1))]));
  check ('four checks, triples of missing bits, filled in', listed ([20, sum(! any (peel (H, patterns (6, 3)), 1))]));
  good = total = 0;
  for name = one_round ()(2:end, 1).'
    G = matrix_of (name{1});
    good += sum (! any (pass (G, eye (columns (G)), sum (G(:, 1)) - 1, 1), 1));
    total += columns (G);
  end
  check ('one wrong bit, A right after one round, of', listed ([good, total]));
  [thresholds_, shares] = schedule (0.02, 4, 8, 50);
  check ('weights 4 and 8, p 0.02, misled in the first round', sprintf ('%.4f', misled (0.02, 8)));
  check ('weights 4 and 8, p 0.02, thresholds', listed (thresholds_));
  check ('weights 4 and 8, p 0.02, shares', listed (shares(1:8), '%.5f'));
  check ('row 1,2,5,6 on the missing bits 2, 3, 4', listed ([1 1 0 0 1 1 0 0] * [0 1 1 1 0 0 0 0].'));
end

opening ();
stopping ();
equations ();
distances ();
erasure_runs ();
flipping ();
wrong ();
thresholds ();
noise_runs ();
gates ();
examples ();
printf ('All chapter 102 numbers reproduced.\n');
