% Tier C: the linear plants' MATLAB scripts (Plant::to_matlab) run in GNU
% Octave.
%
%   octave-cli --no-gui --norc tests/tier_c/run_octave_plant.m <dir> tests/tier_c/octave
%
% For every case in <dir>/octave.txt (written by
% `cargo run --example tier_c -- export <dir>`) it runs <dir>/<case>.m, the
% plant's script with its frequencies appended, and writes <out>/<case>.json:
% - the names the model keeps: the script's own `ss` call, taken verbatim
%   from its header comment, with the control package;
% - the frequency response two ways: C*((i*w*I - A)\B) + D solved
%   directly, and the control package's freqresp of that model.
% - the outputs' steady covariance under white noise of intensity
%   W = 0.3 off the diagonal and 1/i on it (the control package's covar,
%   SLICOT's Lyapunov solver), or null where a mode does not decay: an
%   eigenvalue whose real part is not below -1e-9 of the largest |s|, the
%   crate's own criterion (isstable would read an undamped plant's
%   rounding, which falls on either side of the axis).
% Each response is [frequency][output][input] = [re, im].
1;

function text = numbers(v)
  text = strjoin(arrayfun(@(x) sprintf('%.17g', x), v, 'UniformOutput', false), ', ');
end

function text = quoted(c)
  text = strjoin(cellfun(@(s) ['"' s '"'], c(:)', 'UniformOutput', false), ', ');
end

% G(:, :, k) as nested JSON arrays.
function text = response(G)
  per_frequency = cell(1, size(G, 3));
  for k = 1:size(G, 3)
    per_output = cell(1, size(G, 1));
    for o = 1:size(G, 1)
      entries = arrayfun(@(g) sprintf('[%.17g, %.17g]', real(g), imag(g)), G(o, :, k), 'UniformOutput', false);
      per_output{o} = ['[' strjoin(entries, ', ') ']'];
    end
    per_frequency{k} = ['[' strjoin(per_output, ', ') ']'];
  end
  text = ['[' strjoin(per_frequency, ', ') ']'];
end

function run_case(dir, out, name, source)
  script = fileread(fullfile(dir, [name '.m']));
  eval(script);
  call = regexp(script, '%   (sys = ss\([^\n]*\);)', 'tokens', 'once');
  if isempty(call)
    error('%s: no ss call in the header', name);
  end
  eval(call{1});
  n = rows(A);
  direct = zeros(rows(C), columns(B), numel(frequencies));
  for k = 1:numel(frequencies)
    direct(:, :, k) = C * ((1i * frequencies(k) * eye(n) - A) \ B) + D;
  end
  model = freqresp(sys, frequencies);
  % White noise of intensity W (1/i on the diagonal, 0.3 off it): the
  % outputs' steady covariance where every mode decays, null where not.
  m = columns(B);
  W = 0.3 * (ones(m) - eye(m)) + diag(1 ./ (1:m));
  s = eig(A);
  if max(real(s)) < -1e-9 * max(abs(s))
    covariance = ['[' strjoin(arrayfun(@(o) ['[' numbers(covar(sys, W)(o, :)) ']'], 1:rows(C), 'UniformOutput', false), ', ') ']'];
  else
    covariance = 'null';
  end
  fid = fopen(fullfile(out, [name '.json']), 'w');
  fprintf(fid, '{\n  "source": "%s",\n', source);
  fprintf(fid, '  "frequencies": [%s],\n', numbers(frequencies));
  fprintf(fid, '  "inputs": [%s],\n', quoted(sys.inputname));
  fprintf(fid, '  "outputs": [%s],\n', quoted(sys.outputname));
  fprintf(fid, '  "states": [%s],\n', quoted(sys.statename));
  fprintf(fid, '  "direct": %s,\n', response(direct));
  fprintf(fid, '  "model": %s,\n', response(model));
  fprintf(fid, '  "covariance": %s\n}\n', covariance);
  fclose(fid);
  printf('wrote %s\n', fullfile(out, [name '.json']));
end

args = argv();
if numel(args) ~= 2
  error('usage: run_octave_plant.m <export dir> <out dir>');
end
pkg load control
control = pkg('list', 'control');
source = sprintf('GNU Octave %s, control %s; direct solve, freqresp and covar', OCTAVE_VERSION, control{1}.version);
if ~exist(args{2}, 'dir')
  mkdir(args{2});
end
names = strsplit(strtrim(fileread(fullfile(args{1}, 'octave.txt'))));
for i = 1:numel(names)
  run_case(args{1}, args{2}, names{i}, source);
end
