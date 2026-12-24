% Recompute the numbers of chapter 78 of Error Correction Coding, "Case Study:
% Concatenated Systems".
%
%     octave --no-gui --quiet octave/ch78_case_study_concatenated_systems.m
%
% The twin of python/ch78_case_study_concatenated_systems.py. It prints the same
% lines and stops with exit code 1 at the first number that differs from the text.
% The simulated counts are read from data/ch78/simulation.txt.

1;

function show (label, value, stated)
  if isnumeric (value)
    value = sprintf ('%d', value);
  end
  if isnumeric (stated)
    stated = sprintf ('%d', stated);
  end
  if strcmp (value, stated)
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function out = list (values)
  out = strtrim (sprintf ('%d ', values));
end

function out = db (x)
  out = 10 * log10 (x);
end

function out = q_function (x)
  out = 0.5 * erfc (x / sqrt (2));
end

% The x with Q(x) = p, for p below one half, by bisection.
function low = q_inverse (p)
  low = 0;
  high = 40;
  for k = 1:100
    mid = (low + high) / 2;
    if q_function (mid) > p
      low = mid;
    else
      high = mid;
    end
  end
end

% Word error probability and symbol error rate after a decoder that corrects up
% to t of n symbols and leaves any other word as it is.
function [word, out] = residual (n, t, p)
  terms = zeros (1, n + 1);
  terms(1) = (1 - p) ^ n;
  for i = 1:n
    terms(i + 1) = terms(i) * ((n - i + 1) / i * p / (1 - p));
  end
  word = 0;
  wrong = 0;
  for i = n:-1:(t + 1)
    word = word + terms(i + 1);
    wrong = wrong + i * terms(i + 1);
  end
  out = wrong / n;
end

function [ratios, lengths, failed] = read_record ()
  here = fileparts (mfilename ('fullpath'));
  name = fullfile (here, '..', 'data', 'ch78', 'simulation.txt');
  ratios = zeros (3, 8);
  lengths = zeros (1, 3);
  failed = zeros (0, 5);
  handle = fopen (name);
  while true
    row = fgetl (handle);
    if ! ischar (row)
      break;
    end
    if isempty (row) || row(1) == '#'
      continue;
    end
    part = strsplit (strtrim (row), ' ');
    values = str2double (part(2:end));
    if strcmp (part{1}, 'ratio')
      ratios(2 * values(1) - 2, :) = values(2:end);
    elseif strcmp (part{1}, 'lengths')
      lengths(2 * values(1) - 2) = sum (values(2:end));
    else
      failed(end + 1, :) = values;
    end
  end
  fclose (handle);
end

% Standard error of a total of 20 runs, from the spread of the runs.
function out = error_of_total (count, squares)
  out = sqrt (20 / 19 * (squares - count * count / 20));
end

function out = parity (value)
  out = mod (sum (bitget (value, 1:8)), 2);
end

function out = encode (bits, invert)
  state = 0;
  out = '';
  for u = bits
    window = u * 64 + state;
    out = [out, sprintf('%d%d ', parity (bitand (window, 121)), ...
                        bitxor (parity (bitand (window, 91)), invert))];
    state = floor (window / 2);
  end
  out = strtrim (out);
end

% Longest run of equal channel bits over every state and message, cut off at
% limit steps of the encoder. 0 means that the run was still growing.
function best = longest_run (invert, value, limit)
  first = zeros (1, 128);
  second = zeros (1, 128);
  for window = 0:127
    first(window + 1) = parity (bitand (window, 121));
    second(window + 1) = bitxor (parity (bitand (window, 91)), invert);
  end
  current = -ones (1, 64);
  for window = 0:127
    if second(window + 1) == value
      current(floor (window / 2) + 1) = 1;
    end
  end
  best = 1;
  steps = 0;
  while any (current >= 0) && steps < limit
    following = -ones (1, 64);
    for state = find (current >= 0) - 1
      for u = 0:1
        window = u * 64 + state;
        if first(window + 1) != value
          continue;
        end
        best = max (best, current(state + 1) + 1);
        if second(window + 1) != value
          continue;
        end
        best = max (best, current(state + 1) + 2);
        nxt = floor (window / 2);
        following(nxt + 1) = max (following(nxt + 1), current(state + 1) + 2);
      end
    end
    current = following;
    steps = steps + 1;
  end
  if any (current >= 0)
    best = 0;
  end
end

function small_case ()
  start = 2;
  len = 11;
  m = 3;
  touched = floor (start / m):floor ((start + len - 1) / m);
  show ('symbols touched by the burst', numel (touched), 5);
  show ('fewest symbols 11 bits can touch', ceil (len / m), 4);
  show ('wrong symbols per word at depth 1', numel (touched), '5');
  show ('wrong symbols per word at depth 3', list (histc (mod (touched, 3), 0:2)), '2 2 1');
  show ('seven wrong symbols at depth 3', list (histc (mod (0:6, 3), 0:2)), '3 2 2');

  % Every way to place wrong symbols in small frames against the bound.
  checked = 0;
  for c = [2, 3, 3, 2; 4, 4, 3, 6; 1, 1, 1, 2]
    words = c(1);
    n = c(2);
    t = c(3);
    fewest = words * ones (1, words * n + 1);
    for code = 0:((n + 1) ^ words - 1)
      counts = mod (floor (code ./ (n + 1) .^ (0:words - 1)), n + 1);
      total = sum (counts);
      fewest(total + 1) = min (fewest(total + 1), sum (counts > t));
    end
    for total = 0:(words * n)
      bound = max (0, ceil ((total - words * t) / (n - t)));
      if fewest(total + 1) != bound
        show ('fewest failed words', fewest(total + 1), bound);
      end
      checked = checked + 1;
    end
  end
  show ('frames checked against the bound', checked, 45);
  show ('bound for 45 wrong symbols in 5 words, E = 8', ceil ((45 - 40) / (255 - 8)), 1);
end

function outer_formula ()
  [word, out] = residual (7, 2, 0.05);
  show ('(7,3), p = 0.05, word', sprintf ('%.3e', word), '3.757e-03');
  show ('(7,3), p = 0.05, symbol', sprintf ('%.3e', out), '1.639e-03');
end

function encoder ()
  show ('impulse response', encode ([1, 0, 0, 0, 0, 0, 0], 0), '11 10 11 11 00 01 11');
  show ('impulse response, C2 inverted', encode ([1, 0, 0, 0, 0, 0, 0], 1), ...
        '10 11 10 10 01 00 10');
  show ('zero message, C2 inverted', encode ([0, 0, 0, 0], 1), '01 01 01 01');
  show ('message 1 0 1', encode ([1, 0, 1], 1), '10 11 01');
  for value = 0:1
    show (sprintf ('longest run of %d, C2 inverted', value), longest_run (1, value, 200), 14);
    show (sprintf ('longest run of %d, C2 as it is', value), longest_run (0, value, 200), 0);
  end
end

function out = failures (failed, e, ratio)
  out = failed(failed(:, 1) == e & failed(:, 2) == ratio, 4:5);
end

function simulated (ratios, lengths, failed)
  names = {'1.5', '2.0', '2.5'};
  stated = {'0.1174', '1.52e-02', '3.72e-02', '16.8', '0.58', '2.98', '9.48', '130';
            '0.1041', '5.10e-03', '1.33e-02', '13.4', '0.59', '2.55', '3.38', '100';
            '0.0912', '1.44e-03', '4.00e-03', '10.7', '0.60', '2.21', '1.02', '60'};
  for k = 1:3
    name = names{k};
    row = num2cell (ratios(k, :));
    [bits, sliced, wrong, symbols, bursts, spanned, longest, touched] = row{:};
    show ([name, ' dB, channel bits wrong'], sprintf ('%.4f', sliced / (2 * bits)), stated{k, 1});
    show ([name, ' dB, decoded bits wrong'], sprintf ('%.2e', wrong / bits), stated{k, 2});
    show ([name, ' dB, symbols wrong'], sprintf ('%.2e', symbols / (bits / 8)), stated{k, 3});
    show ([name, ' dB, mean burst'], sprintf ('%.1f', spanned / bursts), stated{k, 4});
    show ([name, ' dB, wrong share of a burst'], sprintf ('%.2f', wrong / spanned), stated{k, 5});
    show ([name, ' dB, symbols per burst'], sprintf ('%.2f', touched / bursts), stated{k, 6});
    show ([name, ' dB, wrong symbols per word'], ...
          sprintf ('%.2f', 255 * symbols / (bits / 8)), stated{k, 7});
    show ([name, ' dB, longest burst'], longest, stated{k, 8});
    show ([name, ' dB, bursts counted'], lengths(k), bursts);
    show ([name, ' dB, touched symbols all wrong'], touched, symbols);
  end
  show ('Q at 2.0 dB inner', sprintf ('%.4f', q_function (sqrt (10 ^ 0.2))), '0.1040');
  show ('bursts per word at 1.5 dB', sprintf ('%.2f', ratios(1, 5) / 4800), '3.19');
  show ('bits simulated per ratio', ratios(1, 1), 9792000);

  texts = {16, 1, '576+-23 313+-22 217+-17 132+-20 97+-18 76+-10 89+-13';
           8, 1, '2456+-32 2653+-42 2759+-48 2816+-46 2875+-52 2946+-52 2876+-53';
           8, 2, '404+-19 144+-14 90+-13 58+-7 46+-7 34+-7 44+-8'};
  for k = 1:3
    [e, r, text] = texts{k, :};
    cells = '';
    for pair = failures (failed, e, 1 + r / 2)'
      cells = [cells, sprintf('%d+-%.0f ', pair(1), error_of_total (pair(1), pair(2)))];
    end
    show (sprintf ('failed words, E = %d, %s dB', e, names{r}), strtrim (cells), text);
  end
  show ('failed words, E = 16, 2.0 dB', list (failures (failed, 16, 2)(:, 1)), '12 2 0 0 0 0 0');
  show ('failed words, E = 8, 2.5 dB', list (failures (failed, 8, 2.5)(:, 1)), '16 2 0 0 0 0 0');

  formula = {1, 16, '1.56e-02', '74.9', '4.5e-04';
             1, 8, '6.10e-01', '2925.8', '1.1e-02';
             2, 16, '8.27e-08', '0.0', '2.1e-09';
             2, 8, '7.63e-03', '36.6', '1.1e-04';
             3, 16, '9.10e-16', '0.0', '2.2e-17';
             3, 8, '1.17e-06', '0.0', '1.5e-08'};
  for k = 1:6
    r = formula{k, 1};
    e = formula{k, 2};
    bits = ratios(r, 1);
    p = ratios(r, 4) / (bits / 8);
    [word, out] = residual (255, e, p);
    head = sprintf ('formula, %s dB, E = %d, ', names{r}, e);
    show ([head, 'word'], sprintf ('%.2e', word), formula{k, 3});
    show ([head, 'failures in 4800'], sprintf ('%.1f', 4800 * word), formula{k, 4});
    show ([head, 'bit'], sprintf ('%.1e', out * (ratios(r, 3) / bits) / p), formula{k, 5});
  end
  p = ratios(1, 4) / (ratios(1, 1) / 8);
  show ('formula, (232,200) at 1.5 dB, word', sprintf ('%.2e', residual (232, 16, p)), '6.51e-03');
end

function frames ()
  show ('rate with Golay outer code', sprintf ('%.2f', 0.5 * 0.5), '0.25');
  show ('rate with (255,223)', sprintf ('%.4f', 223 / 510), '0.4373');
  show ('rate gained', sprintf ('%.2f', 223 / 510 / 0.25), '1.75');
  show ('overhead of (255,223) in percent', sprintf ('%.1f', 3200 / 223), '14.3');
  show ('(19/5.2)^2', sprintf ('%.1f', (19 / 5.2) ^ 2), '13.4');
  show ('(10/5.2)^2', sprintf ('%.1f', (10 / 5.2) ^ 2), '3.7');
  show ('115200 / 13.35', sprintf ('%.0f', 115200 / (19 / 5.2) ^ 2), '8629');
  show ('29900 over that', sprintf ('%.1f', 29900 / (115200 / (19 / 5.2) ^ 2)), '3.5');
  depths = [1, 2, 3, 4, 5, 8];
  show ('information bits, E = 16', list (8 * 223 * depths), '1784 3568 5352 7136 8920 14272');
  show ('information bits, E = 8', list (8 * 239 * depths), '1912 3824 5736 7648 9560 15296');
  show ('codeblock at depth 5', 8 * 255 * 5, 10200);
  show ('with the marker', 10200 + 32, 10232);
  show ('channel bits', 2 * 10232, 20464);
  show ('rate with the marker, E = 16', sprintf ('%.4f', 8920 / 20464), '0.4359');
  show ('rate with the marker, E = 8', sprintf ('%.4f', 9560 / 20464), '0.4672');
  show ('rate without the marker, E = 8', sprintf ('%.4f', 239 / 510), '0.4686');
  show ('ratio lost to (255,223)', sprintf ('%.2f', db (255 / 223)), '0.58');
  show ('ratio lost to (255,239)', sprintf ('%.2f', db (255 / 239)), '0.28');
  fill = 8920 - 8000;
  show ('virtual fill for 8000 bits', fill, 920);
  show ('fill symbols per word', list ([floor(fill / 40), mod(fill, 40)]), '23 0');
  show ('shortened codeblock', 8000 + 1280, 9280);
  show ('channel bits after fill', 2 * (9280 + 32), 18624);
  show ('rate after fill', sprintf ('%.4f', 8000 / 18624), '0.4296');
  show ('burst bound at depths 1 and 5', list ([15 * 8 + 1, 79 * 8 + 1]), '121 633');
  show ('symbols a burst of 130 bits can touch', max (floor (((0:7) + 129) / 8) + 1), 18);
  show ('at depth 5, per word', ceil (18 / 5), 4);
end

function out = outer (e)
  p = 1 - (1 - e) ^ 8;
  [~, rate] = residual (255, 8, p);
  out = rate * e / p;
end

function staircase ()
  show ('BCH(1022,990)', list ([510 + 512, 1022 - 32]), '1022 990');
  show ('block', 512 * 510, 261120);
  show ('information and parity of a block', list ([512 * 478, 512 * 32]), '244736 16384');
  show ('rate', sprintf ('%.4f %.4f', 478 / 510, 239 / 255), '0.9373 0.9373');
  show ('two frames', 2 * 130560, 261120);
  show ('overhead in percent', sprintf ('%.1f', 100 * 32 / 478), '6.7');
  show ('seven blocks', 7 * 261120, 1827840);
  show ('wrong bits per 1022, 0.0045', sprintf ('%.1f', 1022 * 0.0045), '4.6');
  show ('wrong bits per 510, 0.0045', sprintf ('%.1f', 510 * 0.0045), '2.3');
  show ('rows beyond 3 errors, 510 bits', sprintf ('%.2f', residual (510, 3, 0.0045)), '0.20');
  show ('rows beyond 3 errors, 1022 bits', sprintf ('%.2f', residual (1022, 3, 0.0045)), '0.67');

  rate = 239 / 255;
  x_out = q_inverse (1e-15);
  show ('Q inverse of 1e-15', sprintf ('%.3f %.2f', x_out, 2 * db (x_out)), '7.941 18.00');
  table = {4.75e-3, 1e-9, '8.28 7.28 7.00'; 4.71e-3, 1e-10, '8.29 7.78 7.50';
           4.67e-3, 1e-11, '8.30 8.23 7.95'; 4.62e-3, 1e-12, '8.31 8.64 8.35';
           4.58e-3, 1e-13, '8.32 9.00 8.72'; 4.54e-3, 1e-14, '8.33 9.34 9.06';
           4.50e-3, 1e-15, '8.34 9.66 9.38'};
  for k = 1:7
    [p, out, stated] = table{k, :};
    gross = 2 * db (q_inverse (out) / q_inverse (p));
    show (sprintf ('input %.2e, output %.0e', p, out), ...
          sprintf ('%.2f %.2f %.2f', 2 * db (q_inverse (p)), gross, gross + db (rate)), stated);
  end
  x_in = q_inverse (4.5e-3);
  show ('Q inverse of 0.0045', sprintf ('%.3f', x_in), '2.612');
  show ('rate in dB', sprintf ('%.2f', db (rate)), '-0.28');
  show ('uncoded Eb/N0 at 1e-15', sprintf ('%.2f', db (x_out ^ 2 / 2)), '14.99');
  show ('staircase Es/N0 and Eb/N0', ...
        sprintf ('%.2f %.2f', db (x_in ^ 2 / 2), db (x_in ^ 2 / 2 / rate)), '5.33 5.61');
  show ('input error rate at 9.41 dB net', ...
        sprintf ('%.2e', q_function (x_out / 10 ^ ((9.41 - db (rate)) / 20))), '4.63e-03');

  low = 1e-6;
  high = 1e-2;
  for k = 1:100
    mid = sqrt (low * high);
    if outer (mid) < 1e-15
      low = mid;
    else
      high = mid;
    end
  end
  gross = 2 * db (x_out / q_inverse (low));
  show ('(255,239) input for 1e-15', sprintf ('%.2e', low), '8.26e-05');
  show ('(255,239) gross and net gain', sprintf ('%.2f %.2f', gross, gross + db (rate)), '6.48 6.20');
  show ('input rates compared', sprintf ('%.0f', 4.5e-3 / low), '54');
  show ('(255,239) at 0.0045', sprintf ('%.1e', outer (4.5e-3)), '3.1e-03');
  show ('wrong symbols per word at 0.0045', sprintf ('%.2f', 255 * (1 - (1 - 4.5e-3) ^ 8)), '9.04');

  show ('bits for no error at 95 percent', sprintf ('%.2e', log (20) / 1e-15), '3.00e+15');
  show ('bits for 100 errors', sprintf ('%.0e', 100 / 1e-15), '1e+17');
  show ('bits for 100 patterns of 16', sprintf ('%.1e', 1600 / 1e-15), '1.6e+18');
  show ('days at 100 Gbit/s', sprintf ('%.1f', 1e17 / 1e11 / 86400), '11.6');
  show ('years at 1 Mbit/s', sprintf ('%.0f', 1e17 / 1e6 / 86400 / 365.25), '3169');
end

function comparison (ratios)
  half = db (0.5);
  show ('Es/N0 at 2.5 dB inner', sprintf ('%.2f', 2.5 + half), '-0.51');
  show ('Eb/N0 with Golay', sprintf ('%.2f', 2.5 - half), '5.51');
  show ('Eb/N0 with (255,223)', sprintf ('%.2f', 2.5 + db (255 / 223)), '3.08');
  show ('Eb/N0 with (255,239)', sprintf ('%.2f', 2.5 + db (255 / 239)), '2.78');
  show ('Eb/N0 with (255,223) at 2.0 inner', sprintf ('%.2f', 2.0 + db (255 / 223)), '2.58');
  show ('staircase over (255,223)', sprintf ('%.2f', 5.61 - 3.08), '2.53');
  show ('rate ratio', sprintf ('%.2f', (239 / 255) / (223 / 510)), '2.14');
  [word, out] = residual (24, 3, ratios(3, 3) / ratios(3, 1));
  show ('Golay at 2.5 dB inner', sprintf ('%.1e %.1e', word, out), '4.5e-08 7.4e-09');
end

[ratios, lengths, failed] = read_record ();
small_case ();
outer_formula ();
encoder ();
simulated (ratios, lengths, failed);
frames ();
staircase ();
comparison (ratios);
printf ('All chapter 78 numbers reproduced.\n');
