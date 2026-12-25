% Recompute the numbers of chapter 90 of Error Correction Coding, "Lab: Viterbi Design Space".
%
%   octave --no-window-system --norc --quiet octave/ch90_lab_viterbi_design_space.m
%
% The Octave twin of python/ch90_lab_viterbi_design_space.py. It prints the same lines, which
% tools/compare-routes.sh checks, and exits with 1 if a number differs from data/ch90/stated.txt.
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
%
% Decoder d of the records is column d + 1. Decoder 0 has unrounded values and the whole walk. A table of
% designs has a row for each width q = 2, 3, 4, 5 and a column for each depth 32, 48, 64, 96. A list of
% designs holds the places in that table read row by row, so that place 4(q - 2) + k is the k-th depth.

1;
addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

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
    WRONG = WRONG + 1;
  end
end

function head (title)
  printf ('== %s\n', title);
end

function name = data_file (name)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch90', name);
end

function read_stated ()
  global STATED USED WRONG
  STATED = containers.Map ();
  USED = {};
  WRONG = 0;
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

function s = joined (v)
  s = strtrim (sprintf ('%d ', v));
end

function v = depths ()
  v = [32 48 64 96];
end

function s = design_name (place)
  s = sprintf ('%d/%d', 2 + floor ((place - 1) / 4), depths ()(mod (place - 1, 4) + 1));
end

function s = names (places)
  s = strjoin (arrayfun (@design_name, places, 'UniformOutput', false), ' ');
end

function v = by_place (table)
  v = table.'(:).';
end

function w = metric_width (q)
  w = 2;
  while (2 ^ (w - 1) - 1 < 10 * (2 ^ (q - 1) - 1))
    w = w + 1;
  end
end

function weights = least_weights (m, generators)
  states = 2 ^ m;
  labels = zeros (1, 2 * states);
  for w = 0:2 * states - 1
    for g = generators
      labels(w + 1) = labels(w + 1) + mod (sum (dec2bin (bitand (w, g)) == '1'), 2);
    end
  end
  best = Inf (1, states);
  best(states / 2 + 1) = labels(states + 1);
  changed = true;
  while (changed)
    changed = false;
    for s = 1:states - 1
      for bit = 0:1
        contents = bit * states + s;
        t = floor (contents / 2);
        if (t > 0 && best(s + 1) + labels(contents + 1) < best(t + 1))
          best(t + 1) = best(s + 1) + labels(contents + 1);
          changed = true;
        end
      end
    end
  end
  weights = [best(3) + labels(3) + labels(2), best(2) + labels(2), best(4) + labels(4) + labels(2)];
end

function grid ()
  head ('The grid');
  for q = 2:5
    top = 2 ^ (q - 1) - 1;
    w = metric_width (q);
    show (sprintf ('%d bits, largest value, bound, metric width, its limit', q), ...
          joined ([top, 10 * top, w, 2 ^ (w - 1) - 1]));
  end
  for t = depths ()
    show (sprintf (['groups of %d ticks, memory bits for one and two ticks per clock, ' ...
                    'clocks to the message bit'], t), ...
          joined ([3 * t * 64 + 8 * t, 3 * t * 64 + 4 * t, 4 * t + 3, 2 * t + 3]));
  end
  show ('171/133, least weights into state 0 for the dropped bits 01, 10, 11', ...
        joined (least_weights (6, [121 91])));
  show ('5/7, least weights into state 0 for the dropped bits 01, 10, 11', joined (least_weights (2, [5 7])));
end

function rows = numbers (name)
  rows = dlmread (data_file (name), ' ', 1, 0);
end

function steps ()
  head ('The steps');
  record = numbers ('steps.txt');
  n = 400000;
  for q = 2:5
    rows = record(record(:, 1) == q, :);
    wrong = rows(:, 3);
    products = rows(:, 4:11);
    [~, b] = min (wrong);
    show (sprintf ('%d bits, best step, wrong bits, largest value times step', q), ...
          sprintf ('%.2f %d %.2f', rows(b, 2) / 100, wrong(b), (2 ^ (q - 1) - 1) * rows(b, 2) / 100));
    parts = {};
    for i = 1:numel (wrong)
      if (i != b)
        extra = wrong(i) - wrong(b);
        squares = products(i, i) + products(b, b) - 2 * products(i, b);
        half = 196 * sqrt (squares - extra * extra / n) / wrong(b);
        parts{end+1} = sprintf ('%.2f %.1f+-%.1f', rows(i, 2) / 100, 100 * extra / wrong(b), half);
      end
    end
    show (sprintf ('%d bits, more wrong bits in percent at the other steps', q), strjoin (parts, ' '));
  end
end

function points = rates (name)
  record = numbers (name);
  points = struct ('db', {}, 'words', {}, 'bits', {}, 'events', {}, 'products', {});
  for k = 1:rows (record) / 21
    part = record(21 * (k - 1) + (1:21), :);
    points(k).db = part(1, 1);
    points(k).words = part(1, 2);
    points(k).bits = part(:, 5).';
    points(k).events = part(:, 6).';
    points(k).products = part(:, 7:27);
  end
end

function c = column (q, k)
  % k is 0 for the whole walk and 1 to 4 for a depth
  c = 2 + 5 * (q - 2) + k;
end

function v = rate (point, c)
  n = point.words;
  b = point.bits(c);
  v = [100 * b / n, 196 * sqrt((point.products(c, c) / n - (b / n) ^ 2) / n)];
end

function v = logs (points, c)
  v = arrayfun (@(p) log (p.bits(c) / p.words / 1000), points);
end

function [where, gradient] = crossing (points, c, goal)
  v = logs (points, c);
  want = log (goal);
  i = find (v(1:end-1) >= want & v(2:end) < want, 1);
  gap = points(i + 1).db - points(i).db;
  drop = v(i) - v(i + 1);
  where = points(i).db + gap * (v(i) - want) / drop;
  gradient = zeros (1, numel (points));
  gradient(i) = gap * (want - v(i + 1)) / drop ^ 2;
  gradient(i + 1) = gap * (v(i) - want) / drop ^ 2;
end

function [value, half] = loss (points, a, b, goal)
  [xa, ga] = crossing (points, a, goal);
  [xb, gb] = crossing (points, b, goal);
  variance = 0;
  for i = find (ga != 0 | gb != 0)
    p = points(i);
    n = p.words;
    u = -ga(i) * n / p.bits(a);
    v = gb(i) * n / p.bits(b);
    together = @(c, d) p.products(c, d) / n - p.bits(c) / n * p.bits(d) / n;
    variance = variance + (u * u * together (a, a) + v * v * together (b, b) + 2 * u * v * together (a, b)) / n;
  end
  value = xb - xa;
  half = 1.96 * sqrt (variance);
end

function where = curved (points, d, goal)
  v = logs (points, d);
  want = log (goal);
  i = find (v(1:end-1) >= want & v(2:end) < want, 1);
  j = min (i, numel (v) - 2);
  c = (v(j + 2) - 2 * v(j + 1) + v(j)) / 2;
  b = v(j + 1) - v(j) - c;
  low = 0;
  high = 2;
  for k = 1:50
    middle = (low + high) / 2;
    if (v(j) + b * middle + c * middle * middle > want)
      low = middle;
    else
      high = middle;
    end
  end
  where = points(j).db + 0.5 * low;
end

function table = losses (points, goal)
  table = zeros (4, 4);
  for q = 2:5
    for k = 1:4
      table(q - 1, k) = loss (points, 1, column (q, k), goal);
    end
  end
end

function s = loss_text (form, points, a, b, goal)
  [value, half] = loss (points, a, b, goal);
  s = sprintf (form, value, half);
end

function simulation (points)
  head ('Error rates');
  show ('messages at each point', joined ([points.words]));
  show ('wrong bits with unrounded values', joined (arrayfun (@(p) p.bits(1), points)));
  show ('error events with unrounded values', joined (arrayfun (@(p) p.events(1), points)));
  grid_columns = [];
  for q = 2:5
    grid_columns = [grid_columns, column(q, 1:4)];
  end
  for db = [3 4]
    p = points([points.db] == db);
    show (sprintf ('%d dB, unrounded, rate in 1e-5', db), sprintf ('%.2f +- %.2f', rate (p, 1)));
    for q = 2:5
      parts = cell (1, 4);
      for k = 1:4
        parts{k} = sprintf ('%.2f+-%.2f', rate (p, column (q, k)));
      end
      show (sprintf ('%d dB, %d bits, rates in 1e-5 for groups of 32, 48, 64, 96', db, q), strjoin (parts, ' '));
    end
    show (sprintf ('%d dB, fewest wrong bits and error events of a design', db), ...
          joined ([min(p.bits(grid_columns)), min(p.events(grid_columns))]));
  end
  parts = cell (1, 4);
  for q = 2:5
    change = arrayfun (@(p) 100 * abs (p.bits(column (q, 4)) / p.bits(column (q, 0)) - 1), points);
    parts{q - 1} = sprintf ('%.2f', max (change));
  end
  show ('groups of 96 against the whole walk, largest change of a rate in percent, by width', strjoin (parts, ' '));
  head ('Losses');
  for goal = [1e-3 1e-4]
    name = goal_name (goal);
    show (sprintf ('%s, unrounded, Eb/N0', name), sprintf ('%.2f', crossing (points, 1, goal)));
    for q = 2:5
      parts = cell (1, 5);
      for k = 0:4
        parts{k + 1} = loss_text ('%.3f+-%.3f', points, 1, column (q, k), goal);
      end
      show (sprintf ('%s, %d bits, loss with the whole walk and for groups of 32, 48, 64, 96', name, q), ...
            strjoin (parts, ' '));
      parts = cell (1, 3);
      for k = 1:3
        parts{k} = loss_text ('%.4f+-%.4f', points, column (q, 0), column (q, k), goal);
      end
      show (sprintf ('%s, %d bits, loss of groups of 32, 48, 64 above the whole walk', name, q), ...
            strjoin (parts, ' '));
    end
    pairs = {4, 3, 5, 2; 3, 2, 4, 1; 4, 3, 5, 3; 3, 3, 4, 2};
    for i = 1:4
      [qa, ka, qb, kb] = pairs{i, :};
      show (sprintf ('%s, loss of %d/%d above %d/%d', name, qb, depths ()(kb), qa, depths ()(ka)), ...
            loss_text ('%.4f +- %.4f', points, column (qa, ka), column (qb, kb), goal));
    end
    show (sprintf ('%s, loss of 5/48 above 4/64 by a parabola', name), ...
          sprintf ('%.4f', curved (points, column (5, 2), goal) - curved (points, column (4, 3), goal)));
    apart = 0;
    for c = grid_columns
      change = loss (points, 1, c, goal) - (curved (points, c, goal) - curved (points, 1, goal));
      apart = max (apart, abs (change));
    end
    show (sprintf ('%s, largest change of a loss by a parabola', name), sprintf ('%.4f', apart));
  end
end

% The designs with the steps 0.75, 0.35, 0.16 and 0.08, on part of the noise of the other record.
function smaller_steps (points)
  head ('Smaller steps');
  show ('smaller steps, messages at each point', joined ([points.words]));
  p = points([points.db] == 4);
  for q = 2:5
    parts = cell (1, 4);
    for k = 1:4
      parts{k} = sprintf ('%.2f+-%.2f', rate (p, column (q, k)));
    end
    show (sprintf ('smaller steps, 4 dB, %d bits, rates in 1e-5 for groups of 32, 48, 64, 96', q), strjoin (parts, ' '));
  end
  for q = 3:5
    parts = cell (1, 4);
    for k = 1:4
      parts{k} = loss_text ('%.3f+-%.3f', points, 1, column (q, k), 1e-4);
    end
    show (sprintf ('smaller steps, 1e-4, %d bits, loss for groups of 32, 48, 64, 96', q), strjoin (parts, ' '));
  end
end

function name = goal_name (goal)
  name = '1e-4';
  if (goal == 1e-3)
    name = '1e-3';
  end
end

function f = cost (designs, form, q, k)
  f = designs.(sprintf ('%s q=%d depth=%d', form, q, depths ()(k)));
end

function a = area (f, price, inverters = 0, flip_flop = 4)
  a = f.two_input + flip_flop * f.flip_flops + price * f.memory_bits + inverters * f.not;
end

function table = areas (designs, price, inverters = 0, flip_flop = 4)
  table = zeros (4, 4);
  for q = 2:5
    for k = 1:4
      table(q - 1, k) = area (cost (designs, 'one', q, k), price, inverters, flip_flop);
    end
  end
end

function places = unbeaten (area_table, loss_table)
  a = by_place (area_table);
  l = by_place (loss_table);
  [~, order] = sort (a);
  places = [];
  for i = order
    beaten = a <= a(i) & l <= l(i);
    beaten(i) = false;
    if (! any (beaten))
      places(end+1) = i;
    end
  end
end

function s = netlist (f)
  s = sprintf ('%d/%d/%d/%d/%d', f.two_input, f.not, f.flip_flops, f.memory_bits, f.depth);
end

function netlists (designs)
  head ('Netlists');
  printf ('(each netlist as gates/inverters/flip-flops/memory bits/levels)\n');
  for form = {'one', 'tree', 'six'}
    for q = 2:5
      parts = cell (1, 4);
      for k = 1:4
        parts{k} = netlist (cost (designs, form{1}, q, k));
      end
      show (sprintf ('%s, %d bits, groups of 32, 48, 64, 96', form{1}, q), strjoin (parts, ' '));
    end
  end
  for name = {'branch_metrics', 'path_metrics_block', 'survivor_traceback', 'path_metrics4_block tree', ...
              'path_metrics4_block six', 'survivor_traceback4'}
    show (['part ' name{1}], netlist (designs.(['part ' name{1}])));
  end
  show ('register bits at the memory outputs, one and two ticks per clock', ...
        joined ([cost(designs, 'one', 4, 3).memory_outputs, cost(designs, 'six', 4, 3).memory_outputs]));
  base = cost (designs, 'one', 4, 3);
  for pair = [3 5 4 4 4; 3 3 2 4 1]
    f = cost (designs, 'one', pair(1), pair(2));
    show (sprintf ('net change from 4/64 to %d/%d, gates, flip-flops, memory bits', pair(1), depths ()(pair(2))), ...
          joined ([f.two_input - base.two_input, f.flip_flops - base.flip_flops, f.memory_bits - base.memory_bits]));
  end
end

function charts (points, designs)
  head ('Loss against area');
  for price = [0.25 1]
    table = areas (designs, price);
    for q = 2:5
      show (sprintf ('price %g, %d bits, areas for groups of 32, 48, 64, 96', price, q), joined (table(q - 1, :)));
    end
    for goal = [1e-3 1e-4]
      show (sprintf ('price %g, %s, unbeaten', price, goal_name (goal)), ...
            names (unbeaten (table, losses (points, goal))));
    end
  end
  lost = losses (points, 1e-4);
  count = 0;
  inside = zeros (1, 16);
  for goal = [1e-3 1e-4]
    for price = [0.25 1]
      for inverters = [0 1]
        for flip_flop = [0 4 8]
          found = unbeaten (areas (designs, price, inverters, flip_flop), losses (points, goal));
          inside(found) = inside(found) + 1;
          count = count + 1;
        end
      end
    end
  end
  show ('lists for all prices tried', sprintf ('%d', count));
  show ('designs that are in every list', names (find (inside == count)));
  show ('designs that are in no list', names (find (inside == 0)));
  even = @(a, b) (area (a, 0) - area (b, 0)) / (b.memory_bits - a.memory_bits);
  show ('price of a memory bit at which 5/48 and 4/64 have equal areas', ...
        sprintf ('%.3f', even (cost (designs, 'one', 5, 2), cost (designs, 'one', 4, 3))));
  show ('price of a memory bit at which 4/32 and 3/48 have equal areas', ...
        sprintf ('%.3f', even (cost (designs, 'one', 4, 1), cost (designs, 'one', 3, 2))));
  for price = [0.25 1]
    table = areas (designs, price);
    row = unbeaten (table, lost);
    a = by_place (table)(row);
    l = by_place (lost)(row);
    show (sprintf ('price %g, 1e-4, loss saved and area paid at each step', price), ...
          strtrim (sprintf ('%.3f/%.0f ', [-diff(l); diff(a)])));
  end
end

function k = first_depth (lost, q, target)
  k = find (lost(q - 1, :) <= target, 1);
  if (isempty (k))
    k = 0;
  end
end

function rule (points, designs)
  head ('The rule');
  for goal = [1e-3 1e-4]
    lost = losses (points, goal);
    l = by_place (lost);
    for price = [0.25 1]
      table = areas (designs, price);
      a = by_place (table);
      tried = 0;
      right = 0;
      narrow = 0;
      last = 0;
      stairs = {};
      for thousandths = 1:1500
        target = thousandths / 1000;
        fits = arrayfun (@(q) first_depth (lost, q, target), 2:5);
        i = find (fits, 1);
        if (isempty (i))
          continue;
        end
        pair = 4 * (i - 1) + fits(i);
        if (i < 4)
          pair(2) = 4 * i + fits(i + 1);
        end
        [~, which] = min (a(pair));
        open = find (l <= target);
        [~, cheapest] = min (a(open));
        best = open(cheapest);
        tried = tried + 1;
        right = right + (pair(which) == best);
        narrow = narrow + (pair(1) == best);
        if (best != last)
          stairs{end+1} = sprintf ('%s@%.3f', design_name (best), target);
          last = best;
        end
      end
      show (sprintf ('price %g, %s, targets, right with both, right with the narrowest width alone', ...
                     price, goal_name (goal)), joined ([tried right narrow]));
      show (sprintf ('price %g, %s, cheapest design from each target in dB', price, goal_name (goal)), ...
            strjoin (stairs, ' '));
    end
  end
end

function radix (designs)
  head ('Two ticks per clock');
  for q = 2:5
    one = cost (designs, 'one', q, 3);
    tree = cost (designs, 'tree', q, 3);
    six = cost (designs, 'six', q, 3);
    show (sprintf ('%d/64, gates of tree and six against one', q), ...
          sprintf ('%.2f %.2f', tree.two_input / one.two_input, six.two_input / one.two_input));
    for price = [0.25 1]
      show (sprintf ('%d/64, price %g, area of two copies, tree, six', q, price), ...
            sprintf ('%.0f %.0f %.0f', 2 * area (one, price), area (tree, price), area (six, price)));
    end
    show (sprintf ('%d/64, ticks per level in thousandths, one, two copies, tree, six', q), ...
          sprintf ('%.1f %.1f %.1f %.1f', 1000 / one.depth, 2000 / one.depth, 2000 / tree.depth, 2000 / six.depth));
  end
  one = cost (designs, 'one', 4, 3);
  for name = {'tree', 'six'}
    f = cost (designs, name{1}, 4, 3);
    show (sprintf ('4/64, price of a memory bit at which two copies equal %s', name{1}), ...
          sprintf ('%.3f', (area (f, 0) - 2 * area (one, 0)) / (2 * one.memory_bits - f.memory_bits)));
  end
end

function bench ()
  head ('The bench');
  record = jsondecode (fileread (data_file ('bench.json')), 'makeValidName', false);
  labels = fieldnames (record.points);
  n = numel (labels);
  one = 0;
  two = 0;
  different = 0;
  link = 0;
  link_wrong = 0;
  widest = zeros (1, 4);
  for i = 1:n
    p = record.points.(labels{i});
    one = one + p.one.clocks;
    two = two + p.two.clocks;
    different = different + sum (cell2mat (struct2cell (p.totals)));
    if (i > 1)
      link = link + p.one.link_bits;
      link_wrong = link_wrong + p.link_wrong;
      k = floor ((i - 2) / 4) + 1;
      widest(k) = max ([widest(k), p.one.widest, p.two.widest]);
      each = p.one.link_bits;
    end
  end
  show ('cases, circuits, of them on the grid', joined ([n, 3 * n, 3 * (n - 1)]));
  show ('clocks with one tick, with two ticks', joined ([one two]));
  show ('clocks with a difference', joined (different));
  show ('bits of the simulated link in each circuit, and in all points', joined ([each link]));
  show ('wrong bits among them, at all points together', joined (link_wrong));
  show ('largest difference of two metrics at one unit on the grid, by width', joined (widest));
  faults = record.faults;
  seen = 0;
  for i = 1:numel (faults)
    f = faults(i);
    seen = seen + (f.(['tree_' f.seen_in]) > 0 && f.(['six_' f.seen_in]) > 0);
  end
  show ('faults planted, caught in both forms', joined ([numel(faults) seen]));
  for kind = {'start', 'order', 'end', 'gap', 'reset', 'marks'}
    show (['faults of the kind ' kind{1}], joined (sum (strcmp ({faults.kind}, kind{1}))));
  end
  less = record.one_bit_less;
  labels = fieldnames (less);
  for i = 1:numel (labels)
    f = less.(labels{i});
    show ([labels{i} ', clocks with a wrong bit, one, tree, six'], joined ([f.one_bits f.tree_bits f.six_bits]));
  end
end

function main ()
  global STATED USED WRONG
  read_stated ();
  points = rates ('rates.txt');
  designs = jsondecode (fileread (data_file ('gates.json')), 'makeValidName', false).designs;
  grid ();
  steps ();
  bench ();
  simulation (points);
  smaller_steps (rates ('short.txt'));
  netlists (designs);
  charts (points, designs);
  rule (points, designs);
  radix (designs);
  missing = setdiff (keys (STATED), USED);
  if (! isempty (missing))
    printf ('stated but never computed:\n');
    printf ('%s\n', missing{:});
  end
  if (! isempty (missing) || WRONG > 0)
    exit (1);
  end
  printf ('All chapter 90 numbers reproduced.\n');
end

main ();
