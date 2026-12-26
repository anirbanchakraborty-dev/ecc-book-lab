% Recompute the numbers of chapter 100 of Error Correction Coding, "Lab: Turbo Convergence".
%
%   octave --no-window-system --norc --quiet octave/ch100_lab_turbo_convergence.m
%
% The Octave twin of python/ch100_lab_turbo_convergence.py. It prints the same lines, which
% tools/compare-routes.sh checks, and exits with 1 if a number differs from data/ch100/stated.txt.
% The records of the simulation are read from data/ch100/, which python/ch100_simulation.py writes.
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
%
% A run is named by its first three words in the records, such as 'sweep 1024 0.8'. How a loss is read
% is described at the top of the Python script.

1;

function show (label, value)
  global STATED USED WRONG
  stated = 'nothing';
  if (isKey (STATED, label))
    stated = STATED(label);
  end
  USED{end+1} = label;
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    WRONG(end+1) = 1;
  end
end

function head (title)
  printf ('== %s\n', title);
end

function name = data_file (chapter, file)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', chapter, file);
end

function out = record_lines (chapter, file)
  % the lines of a record without its comments
  out = strsplit (fileread (data_file (chapter, file)), "\n");
  out = out(! cellfun (@(row) isempty (row) || row(1) == '#', out));
end

function s = joined (form, values)
  s = strtrim (sprintf ([form ' '], values));
end

function s = comma (value)
  s = sprintf ('%d', value);
  for at = numel (s) - 3:-3:1
    s = [s(1:at) ',' s(at+1:end)];
  end
end

function read_records ()
  global COUNTS BLOCKS BOTH NAMES CURVES PATHS
  COUNTS = containers.Map (); BLOCKS = containers.Map (); BOTH = containers.Map ();
  NAMES = containers.Map (); CURVES = containers.Map (); PATHS = containers.Map ();
  for row = record_lines ('ch100', 'errors.txt')
    w = strsplit (row{1}, ' ');
    run = strjoin (w(1:3), ' ');
    COUNTS([run ' ' w{5} ' ' w{6}]) = str2double (w(7:end));
    if (! isKey (NAMES, run))
      NAMES(run) = {};
      BLOCKS(run) = str2double (w{4});
    end
    if (w{6} == 'w')
      NAMES(run) = [NAMES(run) w(5)];
    end
  end
  for row = record_lines ('ch100', 'pairs.txt')
    w = strsplit (row{1}, ' ');
    run = strjoin (w(1:3), ' ');
    names = NAMES(run);
    names = names(find (strcmp (names, w{4})):end);
    for i = 1:numel (names)
      BOTH([run ' ' w{4} ' ' names{i}]) = BOTH([run ' ' names{i} ' ' w{4}]) = str2double (w{4 + i});
    end
  end
  for row = record_lines ('ch100', 'curves.txt')
    w = strsplit (row{1}, ' ');
    add (CURVES, [w{2} ' ' w{1}], str2double (w(3:5)));
  end
  for row = record_lines ('ch100', 'paths.txt')
    w = strsplit (row{1}, ' ');
    add (PATHS, [w{1} ' ' w{3}], str2double (w(5:8)));
  end
end

function add (map, key, values)
  if (isKey (map, key))
    map(key) = [map(key); values];
  else
    map(key) = values;
  end
end

function n = wrong (run, name, iteration)
  global COUNTS
  n = COUNTS([run ' ' name ' w']);
  if (nargin < 3)
    n = n(end);
  else
    n = n(iteration);
  end
end

function p = rate (run, name, varargin)
  global BLOCKS
  p = wrong (run, name, varargin{:}) / BLOCKS(run);
end

function [ratio, half] = ratio_of (first, second, common)
  ratio = second / first;
  half = 1.96 * sqrt ((first + second - 2 * common) / (first * second));
end

function at = read_back (run, target, reference)
  % run holds the first two words. The result is empty outside the Eb/N0 values of the run
  if (strncmp (run, 'sweep', 5))
    x = [0.6 0.8 1.0];
  else
    x = [0.3 0.4 0.5];
  end
  y = arrayfun (@(v) log (rate (sprintf ('%s %.1f', run, v), reference)), x);
  d1 = (y(2) - y(1)) / (x(2) - x(1));
  d2 = (y(3) - y(2)) / (x(3) - x(2));
  bend = (d2 - d1) / (x(3) - x(1));
  curve = @(v) y(1) + (v - x(1)) * d1 + (v - x(1)) * (v - x(2)) * bend;
  goal = log (target);
  at = [];
  if (goal < curve (x(3)) || goal > curve (x(1)))
    return;
  end
  low = x(1);
  high = x(3);
  for i = 1:60
    middle = (low + high) / 2;
    if (curve (middle) > goal)
      low = middle;
    else
      high = middle;
    end
  end
  at = low;
end

function out = loss (run, at, name)
  % the loss and the ends of its interval, or an empty matrix
  global BOTH
  key = sprintf ('%s %.1f', run, at);
  [ratio, half] = ratio_of (wrong (key, 'F'), wrong (key, name), BOTH([key ' F ' name]));
  out = [];
  for s = [0 -1 1]
    place = read_back (run, rate (key, 'F') * ratio * exp (s * half), 'F');
    if (isempty (place))
      out = [];
      return;
    end
    out(end+1) = at - place;
  end
end

function s = loss_text (run, at, name)
  found = loss (run, at, name);
  if (isempty (found))
    s = 'outside';
  else
    s = sprintf ('%.3f +- %.3f', found(1), (found(3) - found(2)) / 2);
  end
end

function y = after (name, ratio, x)
  global CURVES
  points = CURVES(sprintf ('%s %.1f', name, ratio));
  if (x > points(end, 1))
    y = points(end, 2);
    return;
  end
  i = max (2, find (points(:, 1) >= x, 1));
  a = points(i-1, :);
  b = points(i, :);
  y = a(2) + (x - a(1)) / (b(1) - a(1)) * (b(2) - a(2));
end

function at = threshold (name)
  global CURVES
  gaps = [];
  ratios = (-2:7) / 10;
  for ratio = ratios
    points = CURVES(strrep (sprintf ('%s %.1f', name, ratio), ' -0.0', ' 0.0'));
    points = points(points(:, 1) <= 0.98, :);
    gaps(end+1) = min (points(:, 2) - points(:, 1));
  end
  i = find (gaps(1:end-1) < 0 & gaps(2:end) >= 0, 1);
  at = [];
  if (! isempty (i))
    at = ratios(i) - gaps(i) * (ratios(i+1) - ratios(i)) / (gaps(i+1) - gaps(i));
  end
end

function out = staircase (name, ratio, steps)
  x = 0;
  for i = 1:steps
    x = after (name, ratio, x);
    out(i) = x;
  end
end

function table = counted_values (name, half)
  % columns: value in eighths, times right, times wrong
  table = [];
  for row = record_lines ('ch100', 'values.txt')
    w = strsplit (row{1}, ' ');
    if (strcmp (w{3}, name) && str2double (w{4}) == half)
      table(end+1, :) = str2double (w(5:7));
    end
  end
end

function v = llr_of_one (k, ratio)
  v = 4 * k / (3 * k + 12) * 10 ^ (ratio / 10);
end

function h = entropy (p)
  h = -p * log2 (p) - (1 - p) * log2 (1 - p);
end

function s = score (good, bad, value)
  s = 1 - (good * log2 (1 + exp (-value)) + bad * log2 (1 + exp (value))) / (good + bad);
end

function make_branches ()
  % branch 2 s + u + 1 leaves state s with message bit u. IN holds the two branches that enter each state
  global S U N Z IN OUT
  for s = 0:7
    for u = 0:1
      i = 2 * s + u + 1;
      s1 = floor (s / 4);
      s2 = mod (floor (s / 2), 2);
      s3 = mod (s, 2);
      w = mod (u + s2 + s3, 2);
      S(i, 1) = s + 1;
      U(i, 1) = u;
      N(i, 1) = 4 * w + floor (s / 2) + 1;
      Z(i, 1) = mod (w + s1 + s3, 2);
    end
  end
  for n = 1:8
    IN(n, :) = find (N == n)';
    OUT(n, :) = find (S == n)';
  end
end

function new = spread (f, V, Q, back)
  global S U N Z IN OUT
  if (back)
    price = f(N) + V * U + Q * Z;
    new = min (price(OUT), [], 2);
  else
    price = f(S) + V * U + Q * Z;
    new = min (price(IN), [], 2);
  end
end

function worst = needed_start (V, Q)
  global S U N Z IN OUT
  worst = 0;
  for back = [false true]
    for free = 1:40
      cost = [0; Inf(7, 1)];
      for t = 40:-1:1
        if (back)
          price = cost(S) + V * U + Q * Z;
        else
          price = cost(N) + V * U + Q * Z;
        end
        if (t == free)
          price(U == 1) = Inf;
        end
        if (back)
          cost = min (price(IN), [], 2);
        else
          cost = min (price(OUT), [], 2);
        end
      end
      worst = max (worst, max (cost));
    end
  end
end

function most = largest_difference (start, V, Q)
  global S U N Z
  f = g = [0; start * ones(7, 1)];
  fs = gs = zeros (8, 64);
  for i = 1:64
    fs(:, i) = f;
    gs(:, i) = g;
    f = spread (f, V, Q, false);
    g = spread (g, V, Q, true);
  end
  same = U == 0;
  other = ! same;
  a = max (fs, [], 2);
  c = max (gs, [], 2);
  most = max (a(S(same)) + Q * Z(same) + c(N(same)));
  for i = 1:64
    most = max (most, max (min (fs(S(other), i) + Q * Z(other) + gs(N(other), :), [], 1)));
  end
  most = max ([most, max(a), max(c), a(2) + V + Q, c(5) + V + Q]);
end

function small_examples ()
  head ('small examples');
  [ratio, half] = ratio_of (20, 26, 18);
  apart = 1.96 * sqrt (1 / 20 + 1 / 26);
  show ('two decoders on 1000 blocks, ratio and interval on the same blocks', ...
        joined ('%.2f', ratio * exp ([0 -half half])));
  show ('the interval for two sets of blocks', joined ('%.2f', ratio * exp ([-apart apart])));
  show ('value 2, right 24 times and wrong 8 times, real LLR', sprintf ('%.3f', log (3)));
  show ('its information, its score, its score as ln 3', ...
        joined ('%.4f', [1 - entropy(0.25), score(24, 8, 2), score(24, 8, log (3))]));
  claimed = 1 / (1 + exp (-2));
  show ('the divergence of the two distributions', ...
        sprintf ('%.4f', 0.75 * log2 (0.75 / claimed) + 0.25 * log2 (0.25 / (1 - claimed))));
  show ('value 1 right 6 of 10, value 3 right 9 of 10, information and score', ...
        joined ('%.4f', [1 - (entropy (0.6) + entropy (0.9)) / 2, (score (6, 4, 1) + score (9, 1, 3)) / 2]));
  show ('received values 0.62, -1.30, 4.10 and 0.05 in steps of 1/8 within 31', ...
        joined ('%d', max (-31, min (31, round (8 * [0.62 -1.3 4.1 0.05])))));
end

function setting ()
  global UNIT WHOLE BLOCKS
  head ('setting');
  show ('LLR of a received value of 1 at 0.4 dB, k = 6144', sprintf ('%.3f', llr_of_one (6144, 0.4)));
  show ('blocks for the error rates', comma (sum (cell2mat (BLOCKS.values ()))));
  found = sum (ismember (record_lines ('ch100', 'check.txt'), record_lines ('ch99', 'errors.txt')));
  show ('rows of the project''s record found again', sprintf ('%d', found));
  names = {'F', WHOLE, UNIT};
  for i = 1:3
    low = log (rate ('sweep 1024 0.8', names{i}));
    high = log (rate ('sweep 1024 1.0', names{i}));
    places(i) = 0.8 + 0.2 * (low - log (0.01)) / (low - high);
  end
  show ('rounding and windows at a block error rate of 0.01, read as in the project', joined ('%.3f', diff (places)));
end

function iterations ()
  global UNIT COUNTS
  head ('iterations');
  names = {'F', UNIT};
  for ratio = {'0.6', '0.8', '1.0'}
    for name = names
      p = arrayfun (@(i) rate (['sweep 1024 ' ratio{1}], name{1}, i), [2 4 6 8]);
      show (sprintf ('1024 %s %s rates after iterations 2, 4, 6, 8', ratio{1}, name{1}), joined ('%.2g', p));
    end
  end
  for run = {'sweep 1024 0.6', 'sweep 1024 0.8', 'sweep 1024 1.0', 'long 6144 0.4', 'long 6144 0.5'}
    for name = names
      a = wrong (run{1}, name{1}, 8);
      b = wrong (run{1}, name{1}, 6);
      mended = COUNTS([run{1} ' ' name{1} ' m']);
      [factor, half] = ratio_of (a, b, b - mended(6));
      show (sprintf ('%s %s blocks wrong after 6 and 8, ratio', run{1}(index (run{1}, ' ')+1:end), name{1}), ...
            sprintf ('%d %d %.2f %.2f %.2f', b, a, factor * exp ([0 -half half])));
    end
  end
  for name = names
    for run = {{'sweep 1024', 0.8}, {'long 6144', 0.5}}
      [family, ratio] = run{1}{:};
      at = read_back (family, rate (sprintf ('%s %.1f', family, ratio), name{1}, 6), name{1});
      show (sprintf ('%s %.1f %s loss of 6 against 8 iterations', family(end-3:end), ratio, name{1}), sprintf ('%.3f', ratio - at));
    end
  end
  for run = {'series 1024 0.8', 'series 6144 0.5'}
    label = run{1}(8:end);
    counts = arrayfun (@(i) wrong (run{1}, UNIT, i), 8:12);
    show ([label ' wrong blocks of the unit after 8 to 12 iterations'], joined ('%d', counts));
    show ([label ' wrong blocks of F after 8 iterations'], sprintf ('%d', wrong (run{1}, 'F', 8)));
  end
  for run = {'series 1024 0.8', 'series 1024 1.0', 'series 6144 0.5'}
    counts = arrayfun (@(i) wrong (run{1}, 'F', i), [8 12 16]);
    show ([run{1}(8:end) ' F wrong blocks after 8, 12 and 16'], joined ('%d', counts));
  end
  show ('clocks of 8 and 6 iterations, Mbit/s at 500 MHz', ...
        sprintf ('%d %d %.1f %.1f', 16 * 1064, 12 * 1064, 1024 * 500 / (16 * 1064), 1024 * 500 / (12 * 1064)));
end

function stopping ()
  global UNIT WHOLE COUNTS BLOCKS
  head ('stopping');
  for run = {'1024 0.4', '1024 0.6', '1024 0.8', '1024 1.0', '6144 0.3', '6144 0.4', '6144 0.5'}
    for name = {'F', WHOLE, UNIT}
      start = ['series ' run{1} ' ' name{1} ' '];
      a = COUNTS([start 'a']);
      show ([run{1} ' ' name{1} ' iterations with agreement and with a perfect check, wrong with agreement and after 16'], ...
            sprintf ('%.2f %.2f %d %d', a(1) / 2 / BLOCKS(['series ' run{1}]), ...
                     COUNTS([start 'i']) / 2 / BLOCKS(['series ' run{1}]), a(2), wrong (['series ' run{1}], name{1})));
    end
  end
  a = COUNTS(['series 1024 1.0 ' UNIT ' a']);
  show ('1024 1.0 unit, wrong with agreement per block', sprintf ('%.4f', a(2) / BLOCKS('series 1024 1.0')));
  show ('1024 1.0 unit, wrong after 8 iterations', sprintf ('%d', wrong ('series 1024 1.0', UNIT, 8)));
end

function windows ()
  global UNIT WHOLE BOTH NAMES
  head ('windows');
  for start = 'ket'
    for width = [8 16 32 64 128]
      name = sprintf ('%s%d:8:6:8:11', start, width);
      for run = {{'sweep 1024', 0.8}, {'long 6144', 0.5}}
        [family, ratio] = run{1}{:};
        key = sprintf ('%s %.1f', family, ratio);
        if (any (strcmp (NAMES(key), name)))
          show (sprintf ('%s %.1f %s%d wrong blocks, loss', family(end-3:end), ratio, start, width), ...
                sprintf ('%d, %s', wrong (key, name), loss_text (family, ratio, name)));
        end
      end
    end
  end
  show ('1024 0.8 F and whole', sprintf ('%d %d', wrong ('sweep 1024 0.8', 'F'), wrong ('sweep 1024 0.8', WHOLE)));
  show ('6144 0.5 F and whole', sprintf ('%d %d', wrong ('long 6144 0.5', 'F'), wrong ('long 6144 0.5', WHOLE)));
  show ('losses of whole at 1024 0.8 and 6144 0.5', ...
        [loss_text('sweep 1024', 0.8, WHOLE) ', ' loss_text('long 6144', 0.5, WHOLE)]);
  other = 't16:8:6:8:11';
  common = BOTH(['sweep 1024 0.8 ' other ' ' UNIT]);
  show ('1024 0.8 t16 and k32, blocks wrong in both', sprintf ('%d', common));
  [factor, half] = ratio_of (wrong ('sweep 1024 0.8', UNIT), wrong ('sweep 1024 0.8', other), common);
  show ('1024 0.8 ratio of t16 to k32', joined ('%.2f', factor * exp ([0 -half half])));
  other = 't32:8:6:8:11';
  for place = {'sweep 1024 0.8', 'sweep 1024 1.0', 'long 6144 0.5'}
    key = place{1};
    [factor, half] = ratio_of (wrong (key, WHOLE), wrong (key, other), BOTH([key ' ' other ' ' WHOLE]));
    show ([key(find (key == ' ', 1) + 1:end) ' ratio of t32 to whole'], joined ('%.2f', factor * exp ([0 -half half])));
  end
  show ('floating-point log-MAP at 6144 0.3, wrong blocks of L and F', ...
        sprintf ('%d %d', wrong ('long 6144 0.3', 'L'), wrong ('long 6144 0.3', 'F')));
  lead = loss ('long 6144', 0.3, 'L');
  show ('its lead over F', sprintf ('%.3f', -lead(1)));
end

function quantization ()
  global UNIT WHOLE
  head ('quantization');
  tried = cellfun (@(row) strsplit (row, ' '), record_lines ('ch100', 'steps.txt'), 'UniformOutput', false);
  show ('blocks of the runs for the steps', tried{1}{4});
  for bits = 'F6543'
    some = tried(cellfun (@(w) w{1} == bits, tried));
    show (['steps tried for ' bits], strjoin (cellfun (@(w) [w{2} ':' w{3}], some, 'UniformOutput', false), ' '));
  end
  for name = {WHOLE, 'w:8:6:9:12', 'w:8:6:11:16', 'w:6:5:11:16', 'w:3:4:11:16', 'w:1.5:3:11:16', 'w:8:6:7:11', 'w:8:6:6:10', ...
              'w:8:6:8:10', 'w:8:6:8:9', 'w:6:5:7:10', 'w:3:4:6:9', UNIT, 'k32:6:5:7:10', 'k32:4:5:6:10', 'k32:3:4:6:9', ...
              'k16:6:5:7:10'}
    show (['1024 0.8 ' name{1} ' wrong blocks, loss'], ...
          sprintf ('%d, %s', wrong ('sweep 1024 0.8', name{1}), loss_text ('sweep 1024', 0.8, name{1})));
  end
  counts = cellfun (@(name) wrong ('sweep 1024 1.0', name), {'F', WHOLE, 'w:8:6:7:11', 'w:8:6:8:10'});
  show ('1024 1.0 F, whole, 8:6:7:11, 8:6:8:10', joined ('%d', counts));
  show ('6144 0.5 k32:6:5:7:10', loss_text ('long 6144', 0.5, 'k32:6:5:7:10'));
  for pair = [127 63 31 31 31 255 63 58; 31 15 31 15 7 31 31 31]
    start = needed_start (pair(1), pair(2));
    most = largest_difference (start, pair(1), pair(2));
    show (sprintf ('sums up to %d and parity values up to %d, start, largest difference, bits', pair), ...
          sprintf ('%d %d %d', start, most, floor (log2 (most)) + 2));
  end
  first = loss ('sweep 1024', 0.8, WHOLE)(1);
  narrow = loss ('sweep 1024', 0.8, 'w:6:5:7:10')(1);
  for width = [32 16]
    window = loss ('sweep 1024', 0.8, sprintf ('k%d:8:6:8:11', width))(1);
    show (sprintf ('sum of the three parts for k%d:6:5:7:10', width), sprintf ('%.3f', narrow + window - first));
  end
end

function chart ()
  global WHOLE UNIT CURVES PATHS
  head ('chart');
  for name = {'L', 'F', WHOLE, 't32:8:6:8:11', 'w:6:5:7:10', 'w:3:4:6:9', 'e64:8:6:8:11', 'e32:8:6:8:11', 'e16:8:6:8:11'}
    at = threshold (name{1});
    if (isempty (at))
      show (['threshold of ' name{1}], 'none up to 0.7');
    else
      show (['threshold of ' name{1}], sprintf ('%.3f', at));
    end
  end
  base = threshold ('F');
  shifts = cellfun (@(name) threshold (name) - base, {'L', WHOLE, 't32:8:6:8:11', 'w:6:5:7:10', 'w:3:4:6:9'});
  show ('shifts from F of L, whole, t32, w:6:5:7:10, w:3:4:6:9', joined ('%.3f', shifts));
  show ('losses at 1024 0.8 of w:6:5:7:10 and w:3:4:6:9', ...
        [loss_text('sweep 1024', 0.8, 'w:6:5:7:10') ', ' loss_text('sweep 1024', 0.8, 'w:3:4:6:9')]);
  for name = {'L', 'F', WHOLE, 'e32:8:6:8:11'}
    points = CURVES([name{1} ' 0.4']);
    points = points(ismember (points(:, 1), [0 0.5 0.9]), 2:3)';
    show (['0.4 dB ' name{1} ' information and score at 0, 0.5 and 0.9'], joined ('%.4f', points(:)));
  end
  x = [0 0];
  for i = 1:4000
    x = [after('e32:8:6:8:11', 0.4, x(1)), after('e64:8:6:8:11', 0.4, x(2))];
  end
  show ('0.4 dB, where the curves of e32 and e64 cross the diagonal', joined ('%.3f', x));
  loop = PATHS('6144 e32:8:6:8:11');
  show ('the loop with e32 after half iterations 8, 14 and 16, k = 6144', joined ('%.3f', loop([8 14 16], 1)));
  at = [1 2 3 4 8 12 16];
  for name = {'L', 'F', WHOLE}
    stairs = staircase (name{1}, 0.4, 16);
    show (['0.4 dB stairs of ' name{1} ', half iterations 1 to 4, 8, 12, 16'], joined ('%.3f', stairs(at)));
    for k = {'6144', '1024'}
      loop = PATHS([k{1} ' ' name{1}]);
      show (['0.4 dB loop of ' name{1} ', k = ' k{1} ', the same half iterations'], joined ('%.3f', loop(at, 1)));
    end
    loop = PATHS(['6144 ' name{1}]);
    show (['largest distance between stairs and loop of ' name{1} ', k = 6144'], ...
          sprintf ('%.3f', max (abs (stairs' - loop(:, 1)))));
  end
  loop = PATHS(['6144 ' UNIT]);
  show ('0.4 dB loop of the unit, k = 6144', joined ('%.3f', loop(at, 1)));
end

function claims ()
  global UNIT PATHS
  head ('claims');
  unit = llr_of_one (6144, 0.4) / 8;
  for one = {{'L', 4}, {'F', 1}, {'F', 4}, {UNIT, 4}}
    [name, half] = one{1}{:};
    table = counted_values (name, half);
    label = sprintf ('%s half iteration %d', name, half);
    [~, at] = ismember ([8 16 24], table(:, 1));
    real = log (table(at, 2) ./ table(at, 3))';
    show ([label ', claimed LLR of 8, 16 and 24 eighths and the LLR of the counts'], ...
          joined ('%.2f/%.2f', [unit * [8 16 24]; real]));
    show ([label ', 16 eighths right and wrong'], sprintf ('%d %d', table(at(2), 2:3)));
  end
  for name = {'L', 'F', UNIT}
    path = PATHS(['6144 ' name{1}]);
    show ([name{1} ' factors after half iterations 1, 4, 8, 12 and 16'], joined ('%.2f', path([1 4 8 12 16], 3)));
    show ([name{1} ' information, score and score with the factor after half iteration 1'], joined ('%.4f', path(1, [1 2 4])));
  end
  excess = max (cellfun (@(path) max (path(:, 2) - path(:, 1)), PATHS.values ()));
  show ('largest excess of a score over the information, all paths', sprintf ('%.5f', excess));
end

function exercises ()
  global UNIT COUNTS BLOCKS
  head ('exercises');
  lines = record_lines ('ch100', 'exercises.txt');
  starts = find (cellfun (@(row) row(1) == '>', lines));
  first = cellfun (@(row) str2double (strsplit (row, ' ')), lines(starts(1)+1:starts(2)-1), 'UniformOutput', false);
  second = lines(starts(2)+1:end);
  show ('wrong blocks of the four decoders', joined ('%d', cellfun (@(v) v(8), first(1:4:13))));
  table = first(17:end);
  show ('blocks wrong in both, first with each', joined ('%d', table{1}));
  show ('blocks wrong in both, k32 with k48 and with t24', joined ('%d', table{2}(2:3)));
  names = {'k48', 't24'};
  for i = 1:2
    [factor, half] = ratio_of (table{2}(1), table{2 + i}(1), table{2}(1 + i));
    show (['ratio of ' names{i} ' to k32'], joined ('%.2f', factor * exp ([0 -half half])));
  end
  show ('information at 0 and 0.5 for F, e32 and t32', ...
        strjoin (cellfun (@(row) strtok (row, ' '), second, 'UniformOutput', false), ' '));
  labels = {'agreement', 'a perfect check'};
  halves = [COUNTS(['series 1024 0.8 ' UNIT ' a'])(1), COUNTS(['series 1024 0.8 ' UNIT ' i'])];
  for i = 1:2
    clocks = halves(i) / BLOCKS('series 1024 0.8') * 1064;
    show (['the unit at 0.8 dB, clocks with ' labels{i} ', Mbit/s at 500 MHz'], sprintf ('%.0f %.1f', clocks, 1024 * 500 / clocks));
  end
end

global STATED USED WRONG UNIT WHOLE
STATED = containers.Map ();
USED = {};
WRONG = [];
UNIT = 'k32:8:6:8:11';
WHOLE = 'w:8:6:8:11';
order = {};
for row = record_lines ('ch100', 'stated.txt')
  at = index (row{1}, ': ');
  STATED(row{1}(1:at-1)) = row{1}(at+2:end);
  order{end+1} = row{1}(1:at-1);
end
read_records ();
make_branches ();
small_examples ();
setting ();
iterations ();
stopping ();
windows ();
quantization ();
chart ();
claims ();
exercises ();
for label = order
  if (! any (strcmp (USED, label{1})))
    printf ('%s: not computed DIFFERS\n', label{1});
    WRONG(end+1) = 1;
  end
end
if (! isempty (WRONG))
  printf ('%d numbers differ from the chapter.\n', numel (WRONG));
  exit (1);
end
printf ("All chapter 100 numbers reproduced.\n");
