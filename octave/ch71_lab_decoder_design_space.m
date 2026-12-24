% Reproduce the numbers in chapter 71 of Error Correction Coding,
% "Lab: Decoder Design Space", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch71_lab_decoder_design_space.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch71_lab_decoder_design_space.py and prints the same lines,
% which tools/compare-routes.sh checks. The measured counts are read from the records in
% data/ch71/, as in the Python script.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
  elseif (iscell (v))
    s = strjoin (cellfun (@jn, v(:)', 'UniformOutput', false), ' ');
  else
    s = strtrim (sprintf ('%d ', v));
  end
end

function s = yes (v)
  if (v)
    s = 'True';
  else
    s = 'False';
  end
end

function s = commas (v)
  s = sprintf ('%d', v);
  for i = numel (s) - 3:-3:1
    s = [s(1:i), ',', s(i + 1:end)];
  end
end

function same (label, computed, stated)
  c = jn (computed);
  s = jn (stated);
  printf ('  %-62s %-24s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

function r = load_record (name)
  here = fileparts (mfilename ('fullpath'));
  r = jsondecode (fileread (fullfile (here, '..', 'data', 'ch71', name)));
end

function c = cells (v)
  % jsondecode gives a struct array when all entries have the same fields, else a cell
  if (iscell (v))
    c = v(:)';
  else
    c = num2cell (v(:)');
  end
end

% ------------------------------------------------------------------ clocks and memory

function o = solver_clocks (p, t = 8)
  o = 2 * t * ceil ((3 * t + 1) / p);
end

function d = latency (p, w, t = 8)
  d = 2 * floor (255 / w) + solver_clocks (p, t) + 3;
end

function r = fewest_cells (w, t = 8)
  r = 0;
  for p = 1:3 * t + 1
    if (solver_clocks (p, t) + 3 <= floor (255 / w))
      r = p;
      return;
    end
  end
end

% ------------------------------------------------------------------ the measured designs

function s = level_name (cut)
  switch (cut)
    case 0
      s = 'none';
    case 2
      s = 'one';
    case 15
      s = 'all';
  end
end

function out = designs (rows)
  out = struct ('name', {}, 'w', {}, 'p', {}, 'level', {}, 'gates', {}, 'ff', {}, 'path', {}, 'd', {}, 'mem', {});
  for i = 1:numel (rows)
    r = rows{i};
    if (any (strcmp (r.group, {'unit', 'plain'})))
      continue;
    end
    x = struct ();
    old = strcmp (r.group, 'base');
    if (old)
      x.name = sprintf ('old %d', r.p);
      x.w = 1;
      x.level = 'old';
    else
      x.w = r.w;
      x.level = level_name (r.cut);
      x.name = sprintf ('%d/%d/%s', r.w, r.p, x.level);
    end
    x.p = r.p;
    x.gates = r.AND + r.XOR;
    x.ff = r.FF;
    x.path = r.depth;
    x.d = latency (r.p, x.w);
    if (old)
      x.mem = 3 * 255 * 8;
    else
      x.mem = x.d * x.w * 8;
    end
    out(end + 1) = orderfields (x, out);
  end
end

function v = unit (rows, name, varargin)
  for i = 1:numel (rows)
    r = rows{i};
    if (! isfield (r, 'unit') || ! strcmp (r.unit, name))
      continue;
    end
    good = true;
    for k = 1:2:numel (varargin)
      good = good && r.(varargin{k}) == varargin{k + 1};
    end
    if (good)
      v = [r.AND + r.XOR, r.FF, r.depth];
      return;
    end
  end
  error ('no unit %s', name);
end

function x = get (all_, name)
  x = all_(strcmp ({all_.name}, name));
end

function g = faster (a, b, c)
  g = a.w * (b.path + c) - b.w * (a.path + c);
end

function r = wait_time (a, c)
  r = a.d * (a.path + c);
end

function r = beats (a, b, c, axes_)
  g = zeros (1, numel (axes_));
  for i = 1:numel (axes_)
    switch (axes_{i})
      case 'rate'
        g(i) = faster (a, b, c);
      case 'wait'
        g(i) = wait_time (b, c) - wait_time (a, c);
      otherwise
        g(i) = b.(axes_{i}) - a.(axes_{i});
    end
  end
  r = min (g) >= 0 && max (g) > 0;
end

function f = unbeaten (all_, c, axes_)
  f = {};
  for i = 1:numel (all_)
    good = true;
    for j = 1:numel (all_)
      if (beats (all_(j), all_(i), c, axes_))
        good = false;
        break;
      end
    end
    if (good)
      f{end + 1} = all_(i).name;
    end
  end
end

function r = settled (all_, front, top)
  r = true;
  for i = 1:numel (all_)
    b = all_(i);
    inside = any (strcmp (front, b.name));
    beaten = false;
    for j = 1:numel (all_)
      a = all_(j);
      q = [faster(b, a, 0), faster(b, a, top)];
      s = [wait_time(a, 0) - wait_time(b, 0), wait_time(a, top) - wait_time(b, top)];
      if (inside)
        if (j != i && a.gates <= b.gates && ! (all (q > 0) || all (s > 0)))
          r = false;
          return;
        end
      elseif (a.gates < b.gates && all (q <= 0) && all (s <= 0))
        beaten = true;
      end
    end
    if (! inside && ! beaten)
      r = false;
      return;
    end
  end
end

function s = cheapest (all_, good)
  k = find (arrayfun (good, all_));
  [~, i] = min ([all_(k).gates]);
  x = all_(k(i));
  s = sprintf ('%s %d', x.name, x.gates);
end

function s = rate_of (x, c)
  s = sprintf ('%.1f', 1000 * x.w / (x.path + c));
end

% ------------------------------------------------------------------ the checks

function main ()
  rows = cells (load_record ('sweep.json').rows);
  all_ = designs (rows);
  g = @(name) get (all_, name);
  five = {'gates', 'ff', 'mem', 'rate', 'wait'};
  three = {'gates', 'rate', 'wait'};
  two = {'gates', 'rate'};
  levels = {'none', 'one', 'all'};

  section ('The value unit with rows of registers');
  for q = {0, '774 0 43'; 1, '749 24 36'; 2, '763 24 28'; 4, '768 24 29'; 8, '762 16 41'; ...
           6, '757 48 18'; 5, '765 48 20'; 15, '760 88 11'}'
    same (['gates, flip-flops, path with rows ', dec2bin(q{1}, 4)], unit (rows, 'divider', 'cut', q{1}), q{2});
  end
  area = zeros (1, 16);
  paths = zeros (1, 16);
  ones_ = zeros (1, 16);
  for k = 0:15
    v = unit (rows, 'divider', 'cut', k);
    area(k + 1) = v(1);
    paths(k + 1) = v(3);
    ones_(k + 1) = sum (dec2bin (k) == '1');
  end
  for q = {1, '28 41'; 2, '18 30'; 3, '16 23'}'
    k = q{1};
    plural = '';
    if (k > 1)
      plural = 's';
    end
    same (sprintf ('shortest and longest path with %d row%s', k, plural), ...
          [min(paths(ones_ == k)), max(paths(ones_ == k))], q{2});
  end
  same ('paths with rows 0111, 1111, 0110 and 1110', paths([8, 16, 7, 15]), '16 11 18 18');
  same ('fewest and most gates over the 16 units', [min(area), max(area)], '749 774');

  section ('The solver, the syndrome unit and the search unit');
  for q = {2, '1320 450 14', '1334 460 10'; 5, '2131 433 13', '2147 443 10'; 13, '4300 448 13', '4315 458 12'}'
    same (sprintf ('solver with %d cells, as in chapter 70', q{1}), unit (rows, 'solver', 'p', q{1}, 'fast', 0), q{2});
    same (sprintf ('solver with %d cells, early decision', q{1}), unit (rows, 'solver', 'p', q{1}, 'fast', 1), q{3});
  end
  same ('solver with 25 cells', unit (rows, 'solver', 'p', 25, 'fast', 0), '6690 414 12');
  for q = {1, '612 128 6', '1671 275 12'; 3, '923 128 6', '3757 485 13'; 5, '1400 128 7', '5785 695 15'}'
    same (sprintf ('syndrome unit, %d symbols a clock', q{1}), unit (rows, 'syndrome', 'w', q{1}), q{2});
    same (sprintf ('search unit with all rows, %d symbols a clock', q{1}), ...
          unit (rows, 'search', 'w', q{1}, 'cut', 15), q{3});
  end
  same ('search gates for 5 symbols over those for 1', ...
        sprintf ('%.2f', unit (rows, 'search', 'w', 5, 'cut', 15)(1) / unit (rows, 'search', 'w', 1, 'cut', 15)(1)), '3.46');
  same ('syndrome gates for 5 symbols over those for 1', ...
        sprintf ('%.2f', unit (rows, 'syndrome', 'w', 5)(1) / unit (rows, 'syndrome', 'w', 1)(1)), '2.29');

  section ('Clocks, memory and the limit on the cells');
  for q = [1, 255, 2, 208; 3, 85, 5, 80; 5, 51, 9, 48]'
    p = fewest_cells (q(1));
    same (sprintf ('rows of a word, fewest cells, solver clocks, W = %d', q(1)), ...
          [floor(255 / q(1)), p, solver_clocks(p)], q(2:4)');
  end
  same ('fewest cells for W = 15 (0 means none)', fewest_cells (15), 0);
  same ('solver clocks with one cell, and with all 25', [solver_clocks(1), solver_clocks(25)], '400 16');
  same ('solver clocks with 8 and with 9 cells', [solver_clocks(8), solver_clocks(9)], '64 48');
  for q = [1, 2, 721, 5768; 1, 5, 593, 4744; 1, 25, 529, 4232; 3, 5, 253, 6072; 3, 7, 237, 5688; ...
           3, 13, 205, 4920; 3, 25, 189, 4536; 5, 9, 153, 6120; 5, 13, 137, 5480; 5, 25, 121, 4840]'
    d = latency (q(2), q(1));
    same (sprintf ('latency in clocks and memory in bits, W = %d, P = %d', q(1), q(2)), [d, d * q(1) * 8], q(3:4)');
  end
  same ('memory of chapter 70 in bits', 3 * 255 * 8, 6120);

  section ('Simulation and proof');
  b = load_record ('bench.json');
  small = cells (b.small);
  space = cells (b.space);
  runs = [small, space];
  same ('decoder runs, all passed', {numel(runs), yes(all (cellfun (@(r) r.passed, runs)))}, '114 True');
  same ('words sent', commas (sum (cellfun (@(r) r.words, runs))), '179,208');
  same ('runs of RS(255,239) and words in them', [numel(space), sum(cellfun (@(r) r.words, space))], '96 34728');
  kinds = cellfun (@(r) sprintf ('%d ', r.p, r.w, r.cut, r.fast), space, 'UniformOutput', false);
  same ('different RS(255,239) decoders in the runs', numel (unique (kinds)), 48);
  drawn = space(cellfun (@(r) strcmp (r.run, 'random'), space));
  same ('words for each RS(255,239) decoder', unique (cellfun (@(r) r.words, drawn)), '680');
  more = [cells(b.base), cells(b.plain)];
  same ('runs and words of the eleven other decoders', {numel(more), sum(cellfun (@(r) r.words, more)), ...
        yes(all (cellfun (@(r) r.passed, more)))}, '22 7960 True');
  same ('measured latency equals 2N/W + O + 3 in every run', ...
        yes (all (cellfun (@(r) r.latency == latency (r.p, r.w), space))), 'True');
  divider = cells (b.divider);
  same ('quotients compared for each of the 16 value units', unique (cellfun (@(r) r.compared, divider)), 65536);
  same ('wrong quotients', sum (cellfun (@(r) r.wrong, divider)), 0);
  faults = cells (b.faults);
  same ('planted faults, and those that a run caught', ...
        [numel(faults), sum(cellfun (@(r) ! isempty (r.failed), faults))], '10 10');
  same ('runs that a ring one row shorter fails', sum (cellfun (@(r) numel (r.failed), cells (b.harmless))), 0);
  f = load_record ('formal.json');
  tasks = {};
  for k = fieldnames (f)'
    v = f.(k{1});
    if (! ischar (v))
      tasks = cells (v);
    end
  end
  same ('proofs that passed, and faults that they refused', ...
        [sum(cellfun (@(r) ! r.fault && strcmp (r.verdict, 'PASS'), tasks)), ...
         sum(cellfun (@(r) r.fault && strcmp (r.verdict, 'FAIL'), tasks))], '9 2');

  section ('Whole decoders: gates, flip-flops, path');
  for q = {'old 2', '5639 1082 51'; 'old 5', '6454 1065 51'; 'old 25', '11010 1046 50'; ...
           '1/2/none', '5503 1087 52'; '1/2/one', '5513 1116 33'; '1/2/all', '5528 1205 18'; ...
           '1/5/all', '6349 1188 18'; '1/25/all', '10865 1159 18'; ...
           '3/5/none', '11061 1130 58'; '3/5/one', '10988 1215 35'; '3/5/all', '10984 1456 19'; ...
           '3/13/all', '13124 1471 19'; '3/25/all', '15541 1427 19'; ...
           '5/9/none', '17675 1211 61'; '5/9/one', '17761 1352 39'; '5/9/all', '17431 1745 26'; ...
           '5/13/all', '18811 1729 26'; '5/25/all', '21085 1682 27'}'
    x = g (q{1});
    same (['decoder ', q{1}], [x.gates, x.ff, x.path], q{2});
  end
  plain = rows(cellfun (@(r) strcmp (r.group, 'plain'), rows));
  same ('all rows but the solver of chapter 70: gates and paths, W = 1, 3, 5', ...
        strjoin (cellfun (@(r) sprintf ('%d/%d', r.AND + r.XOR, r.depth), plain, 'UniformOutput', false), ' '), ...
        '5518/18 10914/19 17784/25');
  for q = {1, '52 53 33 35 18 18'; 3, '55 58 34 36 19 19'; 5, '60 64 36 39 26 27'}'
    got = [];
    for k = levels
      v = [all_([all_.w] == q{1} & strcmp ({all_.level}, k{1})).path];
      got = [got, min(v), max(v)];
    end
    same (sprintf ('shortest and longest path for no, one, all rows, W = %d', q{1}), got, q{2});
  end

  section ('Rate and wait in the gate model');
  four = {'old 2', '1/2/all', '3/5/all', '5/9/all'};
  for q = {0, '19.6 55.6 157.9 192.3', '36771 12978 4807 3978'; ...
           5, '17.9 43.5 125.0 161.3', '40376 16583 6072 4743'; ...
           20, '14.1 26.3 76.9 108.7', '51191 27398 9867 7038'}'
    c = q{1};
    same (sprintf ('symbols per 1,000 gate times, overhead %d', c), ...
          cellfun (@(k) rate_of (g (k), c), four, 'UniformOutput', false), q{2});
    same (sprintf ('wait in gate times, overhead %d', c), cellfun (@(k) wait_time (g (k), c), four), q{3});
  end
  a = g ('1/2/all');
  z = g ('old 2');
  same ('rate of 1/2/all over that of chapter 70, overhead 5', sprintf ('%.2f', (z.path + 5) / (a.path + 5)), '2.43');
  same ('gates saved, flip-flops added, memory bits saved', ...
        [z.gates - a.gates, a.ff - z.ff, z.mem - a.mem], '111 123 352');

  section ('Which designs are beaten');
  same ('designs compared', numel (all_), 56);
  for q = [0, 52; 5, 55; 20, 55]'
    same (sprintf ('unbeaten on five axes, overhead %d', q(1)), numel (unbeaten (all_, q(1), five)), q(2));
  end
  front = unbeaten (all_, 5, five);
  names = {all_.name};
  same ('beaten on five axes at overhead 5', names(! ismember (names, front)), 'old 7');
  for c = [0, 5, 20]
    front = unbeaten (all_, c, three);
    same (sprintf ('unbeaten on gates, rate, wait, overhead %d: all, with all rows', c), ...
          [numel(front), sum(cellfun (@(n) strcmp (n(max (1, end - 2):end), 'all'), front))], '18 16');
    same (sprintf ('unbeaten on gates and rate, overhead %d', c), unbeaten (all_, c, two), ...
          '1/2/none 1/2/one 1/2/all 3/5/all 5/9/all');
  end
  same ('the 18 are the same for every overhead from 0 to 50', yes (settled (all_, unbeaten (all_, 5, three), 50)), 'True');
  same ('all 16 decoders with all rows are among the 18', sum (strcmp ({all_.level}, 'all')), 16);

  section ('The three choices, overhead 5');
  same ('a symbol in at most 60 gate times, fewest gates', cheapest (all_, @(x) x.path + 5 <= 60 * x.w), '1/2/none 5503');
  same ('a symbol in at most 10 gate times, fewest gates', cheapest (all_, @(x) x.path + 5 <= 10 * x.w), '3/5/all 10984');
  same ('the same request at overhead 20', cheapest (all_, @(x) x.path + 20 <= 10 * x.w), '5/9/all 17431');
  same ('wait at most 5,000 gate times, fewest gates', cheapest (all_, @(x) wait_time (x, 5) <= 5000), '3/13/all 13124');
  same ('wait at most 4,000 gate times, fewest gates', cheapest (all_, @(x) wait_time (x, 5) <= 4000), '5/25/all 21085');
  same ('the waits of these two', [wait_time(g ('3/13/all'), 5), wait_time(g ('5/25/all'), 5)], '4920 3872');
  for q = {'old 2', '6 33834'; '1/2/all', '3 16584'}'
    x = g (q{1});
    copies = ceil ((x.path + 5) / 10);
    same (sprintf ('copies of %s for a symbol in 10 gate times, gates', q{1}), [copies, copies * x.gates], q{2});
  end
  same ('memory of three copies of 1/2/all, and of 3/5/all', [3 * a.mem, g('3/5/all').mem], '17304 6072');

  section ('Two cells or five');
  y = g ('1/5/all');
  d = [y.gates - a.gates, a.ff - y.ff, a.mem - y.mem];
  same ('gates added, flip-flops saved, bits saved', d, '821 17 1024');
  for q = {4, '0.74'; 6, '0.70'; 8, '0.67'}'
    same (sprintf ('price of a bit in gates at which they tie, flip-flop %d', q{1}), ...
          sprintf ('%.2f', (d(1) - q{1} * d(2)) / d(3)), q{2});
  end
  same ('gates that chapter 70 adds from two cells to five', g ('old 5').gates - z.gates, 815);

  section ('Worked examples and exercises');
  u = g ('5/9/none');
  v = g ('3/5/one');
  same ('rates of 5/9/none and 3/5/one tie at overhead', find (arrayfun (@(c) faster (u, v, c) == 0, 0:99), 1) - 1, 4);
  for q = {0, '82.0 85.7'; 20, '61.7 54.5'}'
    same (sprintf ('their rates at overhead %d', q{1}), {rate_of(u, q{1}), rate_of(v, q{1})}, q{2});
  end
  same ('t = 16: fewest cells for W = 1, 3, 5', arrayfun (@(w) fewest_cells (w, 16), [1, 3, 5]), '7 25 49');
  same ('t = 16: solver clocks for these', arrayfun (@(p) solver_clocks (p, 16), [7, 25, 49]), '224 64 32');
  same ('t = 16, W = 3, P = 25: latency, memory bits', [latency(25, 3, 16), latency(25, 3, 16) * 24], '237 5688');
  same ('solver clocks with 4 and with 5 cells', [solver_clocks(4), solver_clocks(5)], '112 80');

  printf ('\nAll chapter 71 numbers reproduced.\n');
end

main ();
