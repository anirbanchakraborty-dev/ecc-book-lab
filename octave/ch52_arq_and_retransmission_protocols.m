% Reproduce every number in chapter 52 of Error Correction Coding,
% "ARQ and Retransmission Protocols", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch52_arq_and_retransmission_protocols.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
% It is the Octave twin of python/ch52_arq_and_retransmission_protocols.py and
% prints the same lines, which tools/compare-routes.sh checks. Each check prints
% the value computed here beside the value the chapter states, and the program
% stops with exit status 1 at the first pair that disagrees.
%
% The simulations draw the same random numbers as the Python program, through
% octave/common/PyRandom.m, and run every window or timer of one protocol side
% by side, one row of the state for each.

1;
addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = sprintf ('%d', c);
  end
  printf ('  %-66s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    word = 'holds';
  else
    word = 'FAILS';
  end
  printf ('  %-66s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function s = g (value, digits)
  if (nargin < 2)
    digits = 5;
  end
  s = sprintf ('%.*g', digits, value);
end

function s = f4 (value)
  s = sprintf ('%.4f', value);
end

function q = frame_error (p, n)
  q = 1 - (1 - p) .^ n;
end

% Delivered frames per slot, before the factor k/n

function y = stop_and_wait (p_frame, a, tau, q)
  if (nargin < 4)
    q = 0;
  end
  fail = 1 - (1 - p_frame) .* (1 - q);
  y = 1 ./ (1 + a + (1 + tau) .* fail ./ (1 - fail));
end

function y = go_back_n (p_frame, tau)
  y = (1 - p_frame) ./ (1 + tau .* p_frame);
end

function [leave, enter] = two_state (p_frame, burst)
  leave = 1 / burst;
  enter = p_frame * leave / (1 - p_frame);
end

function y = go_back_n_bursts (p_frame, burst, a)
  [leave, enter] = two_state (p_frame, burst);
  again = p_frame + (1 - p_frame) * (1 - leave - enter) ^ (1 + a);
  y = (1 - again) / (1 - again + (1 + a) * enter);
end

% Protocol simulations. Row c of every array belongs to configuration c, and
% column t + 1 to slot t. bad and lost are logical arrays of that shape.

function y = simulate_gbn (bad, window, a, tau, lost)
  [nc, slots] = size (bad);
  ci = (1:nc)';
  sent = -ones (nc, slots);
  start = zeros (nc, slots + max (window) + 1);
  base = nxt = wanted = zeros (nc, 1);
  wait = 1 + tau;
  for t = 0:slots - 1
    c0 = t - a;
    if (c0 >= 1)
      s = sent(:, c0);
      ok = s >= 0 & ! bad(:, c0);
      wanted += ok & s == wanted;
      base += (ok & ! lost(:, c0)) .* (wanted - base);
    end
    late = base < nxt & start(ci + base * nc) + wait <= t;
    nxt = max (nxt + late .* (base - nxt), base);
    go = nxt < base + window;
    sent(:, t + 1) = go .* (nxt + 1) - 1;
    start(ci(go) + nxt(go) * nc) = t;
    nxt += go;
  end
  y = wanted / slots;
end

function y = simulate_sr (bad, window, a)
  [nc, slots] = size (bad);
  ci = (1:nc)';
  sent = -ones (nc, slots);
  done = zeros (nc, slots + max (window) + 1);
  queue = zeros (nc, slots + 1);
  head = tail = base = nxt = zeros (nc, 1);
  for t = 0:slots - 1
    c0 = t - a;
    if (c0 >= 1)
      s = sent(:, c0);
      used = s >= 0;
      hit = used & bad(:, c0);
      if (any (hit))
        queue(ci(hit) + tail(hit) * nc) = s(hit);
        tail += hit;
      end
      fine = used & ! hit;
      done(ci(fine) + s(fine) * nc) = 1;
      d = done(ci + base * nc);
      while (any (d))
        base += d;
        d = done(ci + base * nc);
      end
    end
    again = head < tail;
    fresh = ! again & nxt < base + window;
    sent(:, t + 1) = again .* (queue(ci + head * nc) + 1) + fresh .* (nxt + 1) - 1;
    head += again;
    nxt += fresh;
  end
  y = base / slots;
end

function out = bursty (p_frame, burst, seed, slots)
  [leave, enter] = two_state (p_frame, burst);
  rng = PyRandom (seed);
  u = rng.random (slots + 1);
  state = u(1) < p_frame;
  stay = u >= leave;
  fall = u < enter;
  out = false (1, slots);
  for t = 1:slots
    out(t) = state;
    if (state)
      state = stay(t + 1);
    else
      state = fall(t + 1);
    end
  end
end

% Sequence numbers

function clash = ambiguous (m, ws, wr)
  r = 4 * m;
  x = (r - ws:r + ws - 1)';
  y = r:r + wr - 1;
  gap = x - y;
  clash = any (mod (gap(:), m) == 0 & gap(:) != 0);
end

function s = one_bit_trace (fates)
  frame = 0;
  wanted = 0;
  delivered = [];
  for i = 1:rows (fates)
    there = fates{i, 1};
    back = fates{i, 2};
    if (strcmp (there, 'lost'))
      continue;
    end
    b = mod (frame + strcmp (there, 'flip'), 2);
    if (! strcmp (there, 'bad') && b == wanted)
      delivered(end + 1) = frame;
      wanted = 1 - wanted;
    end
    if (strcmp (back, 'lost'))
      continue;
    end
    reply = mod (wanted + strcmp (back, 'flip'), 2);
    if (reply == mod (frame + 1, 2))
      frame += 1;
    end
  end
  s = strtrim (sprintf ('%d ', delivered));
end

% Cyclic redundancy checks. A polynomial is given by its degree and by its
% coefficients below the leading one, as an integer.

function out = syndromes (low, r, n)
  out = zeros (1, n);
  s = 1;
  for i = 1:n
    out(i) = s;
    s *= 2;
    if (s >= 2 ^ r)
      s = bitxor (s - 2 ^ r, low);
    end
  end
end

function [keys, i, j] = pair_sums (s, first)
  n = numel (s);
  [i, j] = find (triu (ones (n), 1));
  keep = i >= first;
  i = i(keep);
  j = j(keep);
  keys = bitxor (s(i)(:), s(j)(:));
end

function a = weight_four (low, r, n)
  keys = sort (pair_sums (syndromes (low, r, n), 1));
  edges = [0; find(diff (keys) != 0); numel(keys)];
  c = diff (edges);
  a = sum (c .* (c - 1) / 2) / 3;
end

function a = weight_five (low, r, n)
  s = syndromes (low, r, n);
  [keys, i, j] = pair_sums (s, 2);
  [found, where] = ismember (bitxor (keys, s(1)), keys);
  a = sum (n - max (j(found), j(where(found))) + 1) / 6;
end

function count = dual_weights (low, r, n)
  s = syndromes (low, r, n);
  S = mod (floor (s ./ (2 .^ (0:r - 1)')), 2);
  count = zeros (1, n + 1);
  step = 4096;
  for u0 = 0:step:2 ^ r - 1
    u = (u0:u0 + step - 1)';
    U = mod (floor (u ./ 2 .^ (0:r - 1)), 2);
    w = sum (mod (U * S, 2), 2);
    count += accumarray (w + 1, 1, [n + 1, 1])';
  end
end

function s = slip_from_dual (count, r, n, p)
  s = sum (count .* (1 - 2 * p) .^ (0:n)) / 2 ^ r - (1 - p) ^ n;
end

function out = timer_steps (samples)
  out = zeros (numel (samples), 3);
  for i = 1:numel (samples)
    r = samples(i);
    if (i == 1)
      srtt = r;
      var = r / 2;
    else
      var = 0.75 * var + 0.25 * abs (srtt - r);
      srtt = 0.875 * srtt + 0.125 * r;
    end
    out(i, :) = [srtt, var, srtt + 4 * var];
  end
end

function m = bits_for (count)
  m = 0;
  while (2 ^ m < count)
    m += 1;
  end
end

N = 1000;
K = 968;
A = 10;
P_BIT = 1e-4;
SLOTS = 100000;

printf ('Chapter 52: ARQ and Retransmission Protocols\n');
P = frame_error (P_BIT, N);
share = K / N;

section ('The running link');
same ('frame error probability P', g (P), '0.095167');
same ('mean attempts per frame, 1/(1 - P)', g (1 / (1 - P)), '1.1052');
for limit = [2, 4, 7]
  stated = {'', '0.00906', '', '8.2e-05', '', '', '7.07e-08'};
  same (sprintf ('share of frames given up after %d attempts', limit), g (P ^ limit, 3), stated{limit});
end
ack = frame_error (P_BIT, 64);
same ('loss probability of a 64-bit acknowledgment', g (ack, 3), '0.00638');

section ('Stop-and-wait with a timer and a lossy return path');
same ('slots per frame, no losses', g (1 / stop_and_wait (0, A, A)), '11');
same ('efficiency, timer 10 ms, no ACK loss', g (stop_and_wait (P, A, 10) * share), '0.079625');
same ('efficiency, timer 20 ms, no ACK loss', g (stop_and_wait (P, A, 20) * share), '0.073285');
same ('efficiency, timer 50 ms, no ACK loss', g (stop_and_wait (P, A, 50) * share), '0.059154');
same ('efficiency, timer 10 ms, 64-bit ACK', g (stop_and_wait (P, A, 10, ack) * share), '0.079117');
same ('failure F when the ACK rides in a full frame', g (1 - (1 - P) ^ 2), '0.18128');
same ('efficiency, timer 10 ms, ACK in a full frame', g (stop_and_wait (P, A, 10, P) * share), '0.072048');
same ('copies of a good frame sent before its ACK, timer 4 ms', ceil ((1 + A) / 5), '3');

section ('The timer of RFC 6298, samples 10, 12, 9, 20 and 10 ms');
stated = {'10.000', '5.000', '30.000'; '10.250', '4.250', '27.250'; '10.094', '3.500', '24.094'; '11.332', '5.102', '31.738'; '11.166', '4.159', '27.802'};
steps = timer_steps ([10, 12, 9, 20, 10]);
names = {'SRTT', 'RTTVAR', 'RTO'};
for i = 1:5
  for j = 1:3
    same (sprintf ('sample %d, %s', i, names{j}), sprintf ('%.3f', steps(i, j)), stated{i, j});
  end
end

section ('Sequence numbers');
right = true;
for m = 2:16
  for ws = 1:16
    for wr = 1:ws
      right = right && ambiguous (m, ws, wr) == (ws + wr > m);
    end
  end
end
require ('numbers clash exactly when Ws + Wr > M, for M and Ws to 16', right);
same ('one-bit protocol, frame lost, then ACK lost', ...
      one_bit_trace ({'lost', 'ok'; 'ok', 'lost'; 'ok', 'ok'; 'ok', 'ok'; 'ok', 'ok'}), '0 1 2');
same ('frames delivered when a frame number slips', ...
      one_bit_trace ({'ok', 'lost'; 'flip', 'ok'; 'ok', 'ok'; 'ok', 'ok'; 'ok', 'ok'}), '0 0 0 1 2');
same ('frames delivered when a reply number slips', ...
      one_bit_trace ({'ok', 'ok'; 'bad', 'flip'; 'ok', 'ok'; 'ok', 'ok'; 'ok', 'ok'}), '0 3 4');
same ('number bits for go-back-N with W = 11', bits_for (12), '4');
same ('number bits for selective repeat with W = 11', bits_for (22), '5');
same ('number bits for selective repeat with W = 22', bits_for (44), '6');
same ('5G NR, 12-bit numbers, half the space', 2 ^ 11, '2048');
same ('5G NR, 18-bit numbers, half the space', 2 ^ 17, '131072');
same ('TCP, seconds to use 2^32 bytes at 10 Gbit/s', g (2 ^ 32 * 8 / 1e10, 4), '3.436');
same ('TCP, hours to use 2^32 bytes at 1 Mbit/s', g (2 ^ 32 * 8 / 1e6 / 3600, 4), '9.544');

section ('Go-back-N with a timer');
taus = [10, 15, 20, 50];
stated = {'2.1569', '0.44878'; '2.6828', '0.36081'; '3.2087', '0.30168'; '6.364', '0.15211'};
for i = 1:4
  same (sprintf ('timer %d ms, slots per delivered frame', taus(i)), g (1 / go_back_n (P, taus(i))), stated{i, 1});
  same (sprintf ('timer %d ms, efficiency', taus(i)), g (go_back_n (P, taus(i)) * share), stated{i, 2});
end

section ('Finite windows, 100,000 slots, damage drawn with seed 52');
rng = PyRandom (52);
bad = rng.random (SLOTS)(:)' < P;
same ('damaged slots', sum (bad), '9363');
windows = [1; 2; 4; 8; 11; 16; 22; 32; 64];
nw = numel (windows);
% The go-back-N runs of this section and the next two share one pass, which
% takes a third of the time: nine windows, nine pairs of ACK loss and timer,
% and five burst lengths.
rng = PyRandom (53);
draws = rng.random (SLOTS)(:)';
qs = [0.01, 0.1, 0.3];
taus = [10, 11, 13];
lost = kron (draws < qs', true (3, 1)) != 0;
bursts = [2, 5, 10, 20, 50];
trace = false (5, SLOTS);
for i = 1:5
  trace(i, :) = bursty (P, bursts(i), 520 + bursts(i), SLOTS);
end
runs = simulate_gbn ([repmat(bad, nw + 9, 1); trace], ...
                     [windows; 16 * ones(9, 1); 11 * ones(5, 1)], A, ...
                     [A * ones(nw, 1); repmat(taus', 3, 1); A * ones(5, 1)], ...
                     [false(nw, SLOTS); lost; false(5, SLOTS)]);
gbn = runs(1:nw);
sr = simulate_sr (repmat (bad, nw, 1), windows, A);
stated = {'0.0823', '0.0827', '0.0827'; '0.1645', '0.1557', '0.1565'; '0.3290', '0.2738', '0.2827'; '0.6581', '0.4174', '0.4893'; '0.9048', '0.4689', '0.6142'; ...
          '0.9048', '0.4689', '0.7472'; '0.9048', '0.4689', '0.8623'; '0.9048', '0.4689', '0.9029'; '0.9048', '0.4689', '0.9063'};
for i = 1:nw
  w = windows(i);
  bound = min (1, w / (1 + A)) * (1 - P);
  same (sprintf ('window %d, bound (1 - P) min(1, W/(1 + a))', w), f4 (bound), stated{i, 1});
  same (sprintf ('window %d, go-back-N simulated', w), f4 (gbn(i)), stated{i, 2});
  same (sprintf ('window %d, selective repeat simulated', w), f4 (sr(i)), stated{i, 3});
end
same ('go-back-N, W = 11 or more, theorem', f4 (go_back_n (P, A)), '0.4636');
same ('stop-and-wait, theorem', f4 (stop_and_wait (P, A, A)), '0.0823');

section ('Lost acknowledgments in go-back-N, W = 16, ACK losses with seed 53');
y = runs(nw + 1:nw + 9);
stated = {'0.4616', '0.4466', '0.4073', '0.4291', '0.4428', '0.4075', '0.4024', '0.4221', '0.4065'};
for i = 1:9
  same (sprintf ('ACK loss %g, timer %d slots, frames per slot', qs(ceil (i / 3)), taus(mod (i - 1, 3) + 1)), ...
        f4 (y(i)), stated{i});
end
stated = {'0.4636', '0.4421', '0.4045'};
for i = 1:3
  same (sprintf ('no ACK loss, timer %d slots, theorem', taus(i)), f4 (go_back_n (P, taus(i))), stated{i});
end

section ('Bursts, 100,000 slots each, seeds 520 + mean spell');
y = runs(nw + 10:nw + 14);
stated = {'9361', '0.6100', '0.6142'; '9659', '0.7854', '0.7839'; '8953', '0.8499', '0.8580'; '9687', '0.8791', '0.8787'; '10343', '0.8950', '0.8875'};
for i = 1:5
  same (sprintf ('mean spell %d, damaged slots', bursts(i)), sum (trace(i, :)), stated{i, 1});
  same (sprintf ('mean spell %d, go-back-N theorem', bursts(i)), f4 (go_back_n_bursts (P, bursts(i), A)), stated{i, 2});
  same (sprintf ('mean spell %d, go-back-N simulated', bursts(i)), f4 (y(i)), stated{i, 3});
end
same ('theorem at the spell of independent damage, 1/(1 - P)', f4 (go_back_n_bursts (P, 1 / (1 - P), A)), '0.4636');
[leave, enter] = two_state (P, 5);
same ('mean spell 5, chance of leaving', g (leave), '0.2');
same ('mean spell 5, chance of entering', g (enter), '0.021035');
again = P + (1 - P) * (1 - leave - enter) ^ 11;
same ('mean spell 5, chance the retry is damaged too', g (again), '0.15315');

section ('The best frame length, 32 check bits, round trip 10,000 bit times');
lam = -log (1 - P_BIT);
root = (32 + sqrt (32 ^ 2 + 4 * 32 / lam)) / 2;
same ('selective repeat, root of the quadratic', g (root), '581.9');
same ('the short form sqrt(h/p) + h/2', g (sqrt (32 / P_BIT) + 16), '581.69');
n = 33:60000;
Pn = frame_error (P_BIT, n);
curves = [(1 - P_BIT) .^ n; go_back_n(Pn, 10000 ./ n); stop_and_wait(Pn, 10000 ./ n, 10000 ./ n)];
curves = curves .* (1 - 32 ./ n);
names = {'selective repeat', 'go-back-N', 'stop-and-wait'};
stated = {'582', '0.89158', '0.87588'; '666', '0.45267', '0.44878'; '6218', '0.20481', '0.079625'};
for i = 1:3
  [top, at] = max (curves(i, :));
  same (sprintf ('%s, best n', names{i}), n(at), stated{i, 1});
  same (sprintf ('%s, efficiency there', names{i}), g (top), stated{i, 2});
  same (sprintf ('%s, efficiency at n = 1000', names{i}), g (curves(i, 1000 - 32)), stated{i, 3});
end

section ('Accepting a corrupted frame, n = 1000');
c = (1 - P_BIT) ^ N;
year = 365.25 * 86400;
CRC16 = hex2dec ('1021');
CRC32 = hex2dec ('04C11DB7');
a4 = weight_four (CRC16, 16, N);
same ('16-bit check, undetected patterns of weight 4', a4, '1275909');
dual = dual_weights (CRC16, 16, N);
same ('16-bit check, words of the dual code', sum (dual), '65536');
slip16 = slip_from_dual (dual, 16, N, P_BIT);
lead16 = a4 * P_BIT ^ 4 * (1 - P_BIT) ^ (N - 4);
same ('16-bit check, leading term of the slip probability', g (lead16, 4), '1.155e-10');
same ('16-bit check, slip probability s, exact', g (slip16, 4), '1.155e-10');
same ('16-bit check, residual error s/(c + s)', g (slip16 / (c + slip16), 4), '1.277e-10');
same ('the 2^-16 rule, P 2^-16', g (P / 2 ^ 16, 4), '1.452e-06');
same ('the rule over the exact value, 16 bits', g (P / 2 ^ 16 / slip16, 3), '1.26e+04');
same ('16-bit check, days between accepted bad frames', g (1 / (slip16 * 1000) / 86400, 4), '100.2');
same ('the 2^-16 rule, minutes between them', g (1 / (P / 2 ^ 16 * 1000) / 60, 4), '11.48');
s32 = syndromes (CRC32, 32, N);
keys = pair_sums (s32, 1);
require ('CRC-32, no undetected pattern of weight 4 or less', ...
         numel (unique (keys)) == N * (N - 1) / 2 && ! any (ismember (s32, keys)) && all (keys != 0));
a5 = weight_five (CRC32, 32, N);
same ('CRC-32, undetected patterns of weight 5', a5, '3025');
same ('all patterns of weight 5 over 2^32', g (prod (N - (0:4)) / 120 / 2 ^ 32, 4), '1921');
lead32 = a5 * P_BIT ^ 5 * (1 - P_BIT) ^ (N - 5);
same ('CRC-32, leading term of the slip probability', g (lead32, 4), '2.738e-17');
w = 6:29;
choose = cumprod ((N - (0:28)) ./ (1:29));
tail = sum (choose(w) .* P_BIT .^ w .* (1 - P_BIT) .^ (N - w));
same ('CRC-32, estimate of the rest, 2^-32 of the heavier patterns', g (tail / 2 ^ 32, 3), '2.93e-19');
same ('CRC-32, residual error from the leading term', g (lead32 / (c + lead32), 4), '3.027e-17');
same ('the 2^-32 rule, P 2^-32', g (P / 2 ^ 32, 4), '2.216e-11');
same ('the rule over the leading term, CRC-32', g (P / 2 ^ 32 / lead32, 3), '8.09e+05');
same ('the 2^-32 rule, years between accepted bad frames', g (1 / (P / 2 ^ 32 * 1000) / year, 3), '1.43');
same ('CRC-32, millions of years between them', g (1 / (lead32 * 1000) / year / 1e6, 3), '1.16');

same ('one garbled frame in a million, chance per frame of slipping past CRC-32', g (1e-6 / 2 ^ 32, 4), '2.328e-16');
same ('that chance over the CRC-32 leading term', g (1e-6 / 2 ^ 32 / lead32, 3), '8.5');

section ('Worked examples and exercises');
steps = timer_steps ([8, 8]);
same ('two samples of 8 ms, SRTT, RTTVAR and RTO', strtrim (sprintf ('%.5g ', steps(2, :))), '8 3 20');
sat = frame_error (1e-5, N);
same ('satellite hop, P', g (sat), '0.0099502');
same ('satellite hop, go-back-N bits for W = 481', bits_for (482), '9');
same ('satellite hop, selective repeat bits for W = 481', bits_for (962), '10');
same ('satellite hop, bound with 8-bit numbers, W = 128', g (128 / 481 * (1 - sat) * share), '0.25503');
same ('satellite hop, bound with W = 481', g ((1 - sat) * share), '0.95837');
lam5 = -log (1 - 1e-5);
root5 = (48 + sqrt (48 ^ 2 + 4 * 48 / lam5)) / 2;
same ('best n for h = 48 and p = 1e-5', g (root5), '2215');
best5 = round (root5);
same ('efficiency there', g ((1 - 1e-5) ^ best5 * (1 - 48 / best5)), '0.9569');
same ('efficiency at n = 12,000', g ((1 - 1e-5) ^ 12000 * (1 - 48 / 12000)), '0.88337');
same ('a = 40, go-back-N bits', bits_for (42), '6');
same ('a = 40, selective repeat bits', bits_for (82), '7');
same ('largest receive window for M = 8 and Ws = 6', max (find (6 + (1:8) <= 8)), '2');
same ('largest send window for M = 32 and Wr = 9', max (find ((1:32) + 9 <= 32)), '23');
same ('damaged share of frames of 6218 bits', g (frame_error (1e-4, 6218), 3), '0.463');
same ('attempts for a loss below 1e-9 at P = 0.02', find (0.02 .^ (1:49) < 1e-9, 1), '6');
same ('loss after that many attempts', g (0.02 ^ 6, 3), '6.4e-11');
same ('loss after one fewer', g (0.02 ^ 5, 3), '3.2e-09');
same ('go-back-N, P = 0.02, a = 40, timer 40', g (go_back_n (0.02, 40)), '0.54444');
same ('go-back-N, P = 0.02, a = 40, timer 80', g (go_back_n (0.02, 80)), '0.37692');
slip3 = slip_from_dual (dual, 16, N, 1e-3);
c3 = (1 - 1e-3) ^ N;
same ('16-bit check at p = 1e-3, leading term', g (a4 * 1e-3 ^ 4 * (1 - 1e-3) ^ 996, 4), '4.71e-07');
same ('16-bit check at p = 1e-3, exact', g (slip3, 4), '4.867e-07');
same ('clean probability at p = 1e-3', g (c3), '0.3677');
same ('residual error at p = 1e-3', g (slip3 / (c3 + slip3), 4), '1.324e-06');

printf ('\nAll chapter 52 numbers reproduced.\n');
