%% MEAM 5380 HW5
%% Preamble
clc; clear all; close all;
set(groot, 'defaultTextInterpreter', 'Latex');
set(groot, 'defaultLegendInterpreter', 'Latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex');
set(groot, 'defaultLegendInterpreter','latex');
set(groot, 'defaultTextFontSize', 10);
set(groot, 'defaultAxesFontSize', 16);
set(groot, 'defaultLineLineWidth', 2);

% Data: Lee & Moser (2015) channel DNS, UT Austin database. All files in dataDir:
%   Problem 1: LM_Channel_{0180,1000,5200}_mean_prof.*
%   Problem 2: LM_Channel_{1000,2000,5200}_RSTE_k_prof.*, _vel_fluc_prof.*
%              (+ _mean_prof.* for the optional production cross-check)
% Figure labels use the nominal Re in the file name; all calculations use the
% exact Re_tau = y+ / (y/delta) from the data.

dataDir = '.';                  % folder holding the LM data files
outDir  = '.';                  % figures + LaTeX snippets go here
pngDPI  = 300;                  % resolution of the PNG copies of each figure

yn = {'no', 'yes'};
if exist('exportgraphics', 'file')      % R2020a+
    savefig_pdf = @(fh, fn) exportgraphics(fh, fn, 'ContentType', 'vector');
    savefig_png = @(fh, fn) exportgraphics(fh, fn, 'Resolution', pngDPI);
else                                    % older MATLAB / Octave
    savefig_pdf = @(fh, fn) print(fh, fn, '-dpdf');
    savefig_png = @(fh, fn) print(fh, fn, '-dpng', sprintf('-r%d', pngDPI));
end
paper = @(fh, w, h) set(fh, 'PaperUnits', 'inches', 'PaperSize', [w h], ...
                        'PaperPosition', [0 0 w h]);
lnavg = @(f, y) trapz(log(y), f) / (log(y(end)) - log(y(1)));   % average over ln(y+)
cols  = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];       % line colors

%% Problem 1
% Law of the wall. Log region = plateau of beta = y+ dU+/dy+: the longest
% interval in ln(y+) where beta stays within +/- tol of its mid-range value,
% counted as a log layer only if it spans at least a factor minRatio in y+.
% kappa = 1/<beta>, B = <U+ - ln(y+)/kappa> over that interval.
% Outputs: fig_p1_uplus_Re*.{pdf,png}, fig_p1_beta.{pdf,png}, p1_macros.tex, p1_table.tex

% ---------------- settings ----------------
dataDir  = '.';                 % folder holding the LM mean_prof files
outDir   = '.';                 % figures + LaTeX snippets go here
ReNom    = [180 1000 5200];
tol      = 0.01;                % +/- 1% band about mid-range
minRatio = 2.0;                 % plateau must span y_hi/y_lo >= minRatio
ypMin    = 30;                  % search window: above the buffer layer ...
etaMax   = 0.5;                 % ... and below y/delta = 0.5
kapRef   = 0.41;  Bref = 5.2;   % classical constants, shown for reference
kapLM    = 0.384;               % Lee & Moser (2015), reference line on beta plot
ypPlot   = 0.1;                 % left edge of the u+ plots

nRe   = numel(ReNom);
S     = struct([]);

% ---------------- load data + find plateau ----------------
for k = 1:nRe
    d = dir(fullfile(dataDir, sprintf('LM_Channel_*%d_mean_prof.*', ReNom(k))));
    if isempty(d)
        error('No mean_prof file for Re_tau = %d in %s', ReNom(k), dataDir);
    end
    tok   = regexp(d(1).name, 'LM_Channel_(\d+)_', 'tokens', 'once');
    ReLab = str2double(tok{1});          % nominal Re from the file name (label only)
    fn  = fullfile(dataDir, d(1).name);
    txt = fileread(fn);
    C   = textscan(txt, '%f %f %f %f %f %f', 'CommentStyle', '%');
    yd  = C{1};  yp = C{2};  U = C{3};  dUdy = C{4};

    % Re_tau = y+ at the centerline (y/delta = 1). Not parsed from the header:
    % the header's citation line also contains 'Re_tau = 5200'.
    ReTau = yp(end)/yd(end);

    keep = yp > 0;                       % drop the wall point (log axes)
    yd = yd(keep); yp = yp(keep); U = U(keep); dUdy = dUdy(keep);
    beta = yp .* dUdy;                   % indicator function, eq. (1)

    % longest +/- tol band in ln(y+) inside the search window
    idx = find(yp >= ypMin & yd <= etaMax);
    b = beta(idx); y = yp(idx); n = numel(idx);
    best = [1 1]; bestSpan = 0;
    for i = 1:n-1
        bmax = b(i); bmin = b(i);
        for j = i+1:n
            bmax = max(bmax, b(j)); bmin = min(bmin, b(j));
            if (bmax - bmin) > tol*(bmax + bmin), break; end
            span = log(y(j)/y(i));
            if span > bestSpan, bestSpan = span; best = [i j]; end
        end
    end
    if bestSpan == 0                     % no two adjacent points fit the band
        [~, m] = min(abs(gradient(b, log(y))));
        m = min(max(m, 2), n-1); best = [m-1 m+1];
        bestSpan = log(y(best(2))/y(best(1)));
    end
    ii = idx(best(1)):idx(best(2));

    betaBar = lnavg(beta(ii), yp(ii));
    kap     = 1/betaBar;
    Bint    = lnavg(U(ii) - log(yp(ii))/kap, yp(ii));

    S(k).ReNom = ReNom(k);  S(k).ReLab = ReLab;  S(k).ReTau = ReTau;  S(k).file = d(1).name;
    S(k).yd = yd; S(k).yp = yp; S(k).U = U; S(k).beta = beta;
    S(k).ii = ii;
    S(k).ypLo = yp(ii(1));  S(k).ypHi = yp(ii(end));
    S(k).etaLo = yd(ii(1)); S(k).etaHi = yd(ii(end));
    S(k).ratio = exp(bestSpan);
    S(k).betaBar = betaBar; S(k).kap = kap; S(k).B = Bint;
    S(k).dev = max(abs(beta(ii) - betaBar))/betaBar;   % max rel. deviation
    S(k).hasLog = S(k).ratio >= minRatio;
end

% ---------------- print summary ----------------
fprintf('\nband tol = +/-%.1f%%, min span ratio = %.1f, window y+ >= %g, y/delta <= %.2f\n', ...
        100*tol, minRatio, ypMin, etaMax);
fprintf('%6s %9s %17s %17s %7s %7s %7s %6s %4s\n', 'Re', 'Re_tau', ...
        'y+ range', 'y/delta range', 'ratio', 'beta', 'kappa', 'B', 'log');
for k = 1:nRe
    s = S(k);
    fprintf('%6d %9.3f %8.1f-%-8.1f %8.4f-%-8.4f %7.2f %7.3f %7.3f %6.2f %4s\n', ...
        s.ReNom, s.ReTau, s.ypLo, s.ypHi, s.etaLo, s.etaHi, s.ratio, ...
        s.betaBar, s.kap, s.B, yn{s.hasLog + 1});
end

% ---------------- Part A: u+ vs y+, one figure per Re ----------------
for k = 1:nRe
    s = S(k);
    fh = figure('Units', 'inches', 'Position', [1 1 5.5 4.2]); paper(fh, 5.5, 4.2);
    hold on; box on;
    yv = logspace(log10(ypPlot), log10(15), 100);             % sublayer asymptote
    yl = logspace(log10(5), log10(s.ReTau), 200);             % log-law line
    h1 = semilogx(s.yp, s.U, 'k-', 'LineWidth', 1.6);
    h2 = semilogx(yv, yv, 'b--', 'LineWidth', 1.2);
    h3 = semilogx(yl, log(yl)/s.kap + s.B, 'r-.', 'LineWidth', 1.2);
    h4 = semilogx(yl, log(yl)/kapRef + Bref, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0);
    semilogx(s.yp(s.ii), s.U(s.ii), 'r-', 'LineWidth', 4);    % fitted range
    set(gca, 'XScale', 'log', 'FontSize', 11);
    xlim([ypPlot s.ReTau]); ylim([0 1.08*max(s.U)]);
    xlabel('$y^+$', 'Interpreter', 'latex');
    ylabel('$\bar{u}^+$', 'Interpreter', 'latex');
    title(sprintf('$Re_\\tau = %d$', s.ReLab), 'Interpreter', 'latex');
    legend([h1 h2 h3 h4], {'DNS', '$\bar{u}^+ = y^+$', ...
        sprintf('$\\bar{u}^+ = \\ln(y^+)/%.3f + %.2f$', s.kap, s.B), ...
        sprintf('$\\bar{u}^+ = \\ln(y^+)/%.2f + %.1f$', kapRef, Bref)}, ...
        'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 10);
    savefig_pdf(fh, fullfile(outDir, sprintf('fig_p1_uplus_Re%d.pdf', s.ReNom)));
    savefig_png(fh, fullfile(outDir, sprintf('fig_p1_uplus_Re%d.png', s.ReNom)));
end

% ---------------- Part B: beta vs y+, all Re ----------------
fh = figure('Units', 'inches', 'Position', [1 1 6.5 4.5]); paper(fh, 6.5, 4.5);
hold on; box on;
hb = zeros(1, nRe); lab = cell(1, nRe+1); bmaxAll = 0;
for k = 1:nRe
    s = S(k);
    hb(k) = semilogx(s.yp, s.beta, '-', 'Color', cols(k,:), 'LineWidth', 1.4);
    semilogx(s.yp(s.ii), s.beta(s.ii), '-', 'Color', cols(k,:), 'LineWidth', 4.5);
    semilogx([s.ypLo s.ypHi], s.betaBar*[1 1], 'k--', 'LineWidth', 1.0);
    lab{k} = sprintf('$Re_\\tau = %d$', s.ReLab);
    bmaxAll = max(bmaxAll, max(s.beta(s.yp >= 1)));
end
hr = semilogx([1 max([S.ReTau])], [1 1]/kapLM, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0);
lab{end} = sprintf('$1/\\kappa$, $\\kappa = %.3f$ (Lee \\& Moser)', kapLM);
set(gca, 'XScale', 'log', 'FontSize', 11);
xlim([1 max([S.ReTau])]); ylim([0 1.05*bmaxAll]);
xlabel('$y^+$', 'Interpreter', 'latex');
ylabel('$\beta = y^+\, d\bar{u}^+/dy^+$', 'Interpreter', 'latex');
legend([hb hr], lab, 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p1_beta.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p1_beta.png'));

% ---------------- LaTeX snippets ----------------
fid = fopen(fullfile(outDir, 'p1_macros.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
fprintf(fid, '\\newcommand{\\tolPct}{%.0f}\n', 100*tol);
fprintf(fid, '\\newcommand{\\minRatio}{%.1f}\n', minRatio);
fprintf(fid, '\\newcommand{\\ypMinSearch}{%g}\n', ypMin);
fprintf(fid, '\\newcommand{\\etaMaxSearch}{%.1f}\n', etaMax);
for k = 1:nRe
    s = S(k); L = char('A' + k - 1);        % A = 180, B = 1000, C = 5200
    fprintf(fid, '\\newcommand{\\ReTau%s}{%.3f}\n', L, s.ReTau);
    fprintf(fid, '\\newcommand{\\ypLo%s}{%.0f}\n',  L, s.ypLo);
    fprintf(fid, '\\newcommand{\\ypHi%s}{%.0f}\n',  L, s.ypHi);
    fprintf(fid, '\\newcommand{\\etaLo%s}{%.3f}\n', L, s.etaLo);
    fprintf(fid, '\\newcommand{\\etaHi%s}{%.3f}\n', L, s.etaHi);
    fprintf(fid, '\\newcommand{\\ratio%s}{%.2f}\n', L, s.ratio);
    fprintf(fid, '\\newcommand{\\betaBar%s}{%.3f}\n', L, s.betaBar);
    fprintf(fid, '\\newcommand{\\kap%s}{%.3f}\n',  L, s.kap);
    fprintf(fid, '\\newcommand{\\Bint%s}{%.2f}\n', L, s.B);
    fprintf(fid, '\\newcommand{\\dev%s}{%.1f}\n',  L, 100*s.dev);
    if s.hasLog
        v = sprintf(['$\\beta$ has a plateau for $%.0f \\le y^+ \\le %.0f$ ' ...
            '($%.3f \\le y/\\delta \\le %.3f$), a factor of %.2f in $y^+$, with ' ...
            '$\\bar\\beta = %.3f$, hence $\\kappa = 1/\\bar\\beta = %.3f$ and $B = %.2f$. ' ...
            'This is the log-law region.'], s.ypLo, s.ypHi, s.etaLo, s.etaHi, ...
            s.ratio, s.betaBar, s.kap, s.B);
    else
        v = sprintf(['No plateau meets the criterion. The flattest stretch, ' ...
            '$%.0f \\le y^+ \\le %.0f$ ($%.3f \\le y/\\delta \\le %.3f$), spans only a ' ...
            'factor of %.2f $< %.1f$ in $y^+$, so there is no log-law region; ' ...
            'the line in part A ($\\kappa = %.3f$, $B = %.2f$) is a local tangent.'], ...
            s.ypLo, s.ypHi, s.etaLo, s.etaHi, s.ratio, minRatio, s.kap, s.B);
    end
    fprintf(fid, '\\newcommand{\\verdict%s}{%s}\n', L, v);
end
fclose(fid);

fid = fopen(fullfile(outDir, 'p1_table.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
fprintf(fid, '\\begin{tabular}{rrcccccc c}\n\\toprule\n');
fprintf(fid, ['\\multicolumn{2}{c}{$Re_\\tau$} & $y^+$ range & $y/\\delta$ range & $y^+_{hi}/y^+_{lo}$ & ' ...
              '$\\bar\\beta$ & $\\kappa$ & $B$ & log layer?\\\\\n\\midrule\n']);
for k = 1:nRe
    s = S(k);
    fprintf(fid, '%d & (%.1f) & %.0f--%.0f & %.3f--%.3f & %.2f & %.3f & %.3f & %.2f & %s\\\\\n', ...
        s.ReLab, s.ReTau, s.ypLo, s.ypHi, s.etaLo, s.etaHi, s.ratio, ...
        s.betaBar, s.kap, s.B, yn{s.hasLog + 1});
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
fprintf('\nWrote figures, p1_macros.tex and p1_table.tex to %s\n', outDir);

%% Problem 2
% Production and dissipation. TKE budget columns:
%   y/delta | y+ | Production | Turbulent_Transport | Viscous_Transport |
%   Pressure_Strain | Pressure_Transport | Viscous_Dissipation | Balance
% Reynolds stress columns: y/delta | y+ | u'u' | v'v' | w'w' | u'v' | u'w' | v'w' | k
% "Log region" for parts B/C: 3*sqrt(Re_tau) <= y+ <= 0.15*Re_tau (Marusic et al. 2013).
% Variables are suffixed with 2 so nothing from Problem 1 is overwritten.
% Outputs: fig_p2_Peps.{pdf,png}, fig_p2_uvk.{pdf,png}, p2_macros.tex, p2_table.tex

% ---------------- settings ----------------
ReNom2  = [1000 2000 5200];
logLo   = @(Re) 3*sqrt(Re);     % lower edge of log region, y+
logHi   = @(Re) 0.15*Re;        % upper edge of log region, y+
findf = @(Re, tag) dir(fullfile(dataDir, sprintf('LM_Channel_*%d_%s.*', Re, tag)));
loadf = @(fn, ncol) textscan(fileread(fn), repmat('%f ', 1, ncol), 'CommentStyle', '%');

nRe2 = numel(ReNom2);
S2   = struct([]);

% ---------------- load + compute ----------------
for k = 1:nRe2
    R = ReNom2(k);
    dB = findf(R, 'RSTE_k_prof');  dV = findf(R, 'vel_fluc_prof');
    if isempty(dB) || isempty(dV)
        error('Missing RSTE_k_prof or vel_fluc_prof file for Re_tau = %d', R);
    end
    tok   = regexp(dB(1).name, 'LM_Channel_(\d+)_', 'tokens', 'once');
    ReLab = str2double(tok{1});         % nominal Re from the file name (label only)
    Bud = loadf(fullfile(dataDir, dB(1).name), 9);
    Vfl = loadf(fullfile(dataDir, dV(1).name), 9);

    % budget file
    ydB = Bud{1}; ypB = Bud{2};
    P   = Bud{3};
    ep  = abs(Bud{8});                    % dissipation; sign convention varies, use magnitude
    bal = Bud{9};
    ReTau = ypB(end)/ydB(end);          % exact even though the last row is y/delta < 1

    % Reynolds-stress file
    ydV = Vfl{1}; ypV = Vfl{2}; uv = Vfl{6}; kk = Vfl{9};

    % Part A check: global balance over the half channel (P, eps even about
    % the centerline, so this equals the full-channel statement). Integrate
    % in y+; the last row is at y/delta ~ 0.99, the missing sliver is negligible.
    intP = trapz(ypB, P);  intE = trapz(ypB, ep);

    % optional cross-check of the production column
    Pchk = NaN;
    dM = findf(R, 'mean_prof');
    if ~isempty(dM)
        Mpr = loadf(fullfile(dataDir, dM(1).name), 6);
        dUdy = interp1(Mpr{2}, Mpr{4}, ypV, 'linear', 'extrap');
        Puv  = -uv .* dUdy;
        Pint = interp1(ypB, P, ypV, 'linear', 'extrap');
        m    = ypV >= 1 & ypV <= 0.9*ReTau;
        Pchk = max(abs(Puv(m) - Pint(m))) / max(P);
    end

    % profiles (drop wall point for log axes)
    mB = ypB > 0;  mV = ypV > 0;
    S2(k).ReNom = R; S2(k).ReLab = ReLab; S2(k).ReTau = ReTau;
    S2(k).ypB = ypB(mB); S2(k).Pe = P(mB)./ep(mB) - 1;
    S2(k).ypV = ypV(mV); S2(k).uvk = abs(uv(mV))./kk(mV);
    S2(k).intP = intP; S2(k).intE = intE; S2(k).ratioInt = intP/intE;
    S2(k).balRel = max(abs(bal))/max(ep);
    S2(k).Pchk = Pchk;

    % buffer-layer peak of P/eps - 1
    [S2(k).PeMax, i] = max(S2(k).Pe);  S2(k).PeMaxY = S2(k).ypB(i);

    % log-region statistics
    S2(k).yLo = logLo(ReTau);  S2(k).yHi = logHi(ReTau);
    iB = S2(k).ypB >= S2(k).yLo & S2(k).ypB <= S2(k).yHi;
    iV = S2(k).ypV >= S2(k).yLo & S2(k).ypV <= S2(k).yHi;
    S2(k).iB = iB; S2(k).iV = iV;
    S2(k).PeMean = lnavg(S2(k).Pe(iB), S2(k).ypB(iB));
    S2(k).PeLo = min(S2(k).Pe(iB));  S2(k).PeHi = max(S2(k).Pe(iB));
    S2(k).uvkMean = lnavg(S2(k).uvk(iV), S2(k).ypV(iV));
    S2(k).uvkLo = min(S2(k).uvk(iV));  S2(k).uvkHi = max(S2(k).uvk(iV));
    S2(k).Cmu = S2(k).uvkMean^2;
end

% ---------------- print summary ----------------
fprintf('\nPart A: global balance, half channel (int P dy+ / int eps dy+)\n');
for k = 1:nRe2
    s = S2(k);
    fprintf('  Re_tau = %8.3f: int P = %8.4f, int eps = %8.4f, ratio = %.4f | max|balance|/max(eps) = %.1e | P-column check = %.1e\n', ...
        s.ReTau, s.intP, s.intE, s.ratioInt, s.balRel, s.Pchk);
end
fprintf('\nParts B/C: log region 3*sqrt(Re_tau) <= y+ <= 0.15*Re_tau\n');
fprintf('%6s %9s %15s %22s %10s %18s %6s\n', 'Re', 'Re_tau', 'y+ range', ...
        'P/eps-1: mean [min,max]', 'buf. peak', '|uv|/k mean [min,max]', 'Cmu');
for k = 1:nRe2
    s = S2(k);
    fprintf('%6d %9.3f %6.0f-%-6.0f %+7.3f [%+.3f,%+.3f] %4.2f@%4.1f %6.3f [%.3f,%.3f] %6.3f\n', ...
        s.ReNom, s.ReTau, s.yLo, s.yHi, s.PeMean, s.PeLo, s.PeHi, ...
        s.PeMax, s.PeMaxY, s.uvkMean, s.uvkLo, s.uvkHi, s.Cmu);
end

% ---------------- figures ----------------
xmax2 = max([S2.ReTau]);
lab2  = arrayfun(@(s) sprintf('$Re_\\tau = %d$', s.ReLab), S2, 'UniformOutput', false);

% Part B: P/eps - 1
fh = figure('Units', 'inches', 'Position', [1 1 6.5 4.5]); paper(fh, 6.5, 4.5);
hold on; box on; h = zeros(1, nRe2);
for k = 1:nRe2
    s = S2(k);
    h(k) = semilogx(s.ypB, s.Pe, '-', 'Color', cols(k,:), 'LineWidth', 1.4);
    semilogx(s.ypB(s.iB), s.Pe(s.iB), '-', 'Color', cols(k,:), 'LineWidth', 4.5);
end
semilogx([1 xmax2], [0 0], 'k:', 'LineWidth', 1.0);
set(gca, 'XScale', 'log', 'FontSize', 11); xlim([1 xmax2]);
xlabel('$y^+$', 'Interpreter', 'latex');
ylabel('$\mathcal{P}/\varepsilon - 1$', 'Interpreter', 'latex');
legend(h, lab2, 'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p2_Peps.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p2_Peps.png'));

% Part C: |u'v'|/k
fh = figure('Units', 'inches', 'Position', [1 1 6.5 4.5]); paper(fh, 6.5, 4.5);
hold on; box on; h = zeros(1, nRe2);
for k = 1:nRe2
    s = S2(k);
    h(k) = semilogx(s.ypV, s.uvk, '-', 'Color', cols(k,:), 'LineWidth', 1.4);
    semilogx(s.ypV(s.iV), s.uvk(s.iV), '-', 'Color', cols(k,:), 'LineWidth', 4.5);
end
hr = semilogx([1 xmax2], [0.3 0.3], 'k:', 'LineWidth', 1.0);
set(gca, 'XScale', 'log', 'FontSize', 11); xlim([1 xmax2]);
xlabel('$y^+$', 'Interpreter', 'latex');
ylabel('$|\overline{u''v''}|/k$', 'Interpreter', 'latex');
legend([h, hr], [lab2, {'$0.3$ ($C_\mu = 0.09$)'}], ...
       'Interpreter', 'latex', 'Location', 'south', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p2_uvk.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p2_uvk.png'));

% ---------------- LaTeX snippets ----------------
fid = fopen(fullfile(outDir, 'p2_macros.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
for k = 1:nRe2
    s = S2(k); L = char('A' + k - 1);        % A = 1000, B = 2000, C = 5200
    fprintf(fid, '\\newcommand{\\pReTau%s}{%.3f}\n', L, s.ReTau);
    fprintf(fid, '\\newcommand{\\intP%s}{%.4f}\n', L, s.intP);
    fprintf(fid, '\\newcommand{\\intE%s}{%.4f}\n', L, s.intE);
    fprintf(fid, '\\newcommand{\\ratioInt%s}{%.4f}\n', L, s.ratioInt);
    fprintf(fid, '\\newcommand{\\yLo%s}{%.0f}\n', L, s.yLo);
    fprintf(fid, '\\newcommand{\\yHi%s}{%.0f}\n', L, s.yHi);
    fprintf(fid, '\\newcommand{\\PeMean%s}{%+.3f}\n', L, s.PeMean);
    fprintf(fid, '\\newcommand{\\PeLo%s}{%+.3f}\n', L, s.PeLo);
    fprintf(fid, '\\newcommand{\\PeHi%s}{%+.3f}\n', L, s.PeHi);
    fprintf(fid, '\\newcommand{\\PeMax%s}{%.2f}\n', L, s.PeMax);
    fprintf(fid, '\\newcommand{\\PeMaxY%s}{%.0f}\n', L, s.PeMaxY);
    fprintf(fid, '\\newcommand{\\uvkMean%s}{%.3f}\n', L, s.uvkMean);
    fprintf(fid, '\\newcommand{\\uvkLo%s}{%.3f}\n', L, s.uvkLo);
    fprintf(fid, '\\newcommand{\\uvkHi%s}{%.3f}\n', L, s.uvkHi);
    fprintf(fid, '\\newcommand{\\Cmu%s}{%.3f}\n', L, s.Cmu);
end
% trend sentences, decided by the data
pm = abs([S2.PeMean]);  um = [S2.uvkMean];
if all(diff(pm) < 0)
    t1 = 'The departure from local equilibrium in the log region shrinks monotonically with $Re_\tau$.';
elseif all(diff(pm) > 0)
    t1 = 'The departure from local equilibrium in the log region grows with $Re_\tau$.';
else
    t1 = 'The departure from local equilibrium in the log region shows no monotonic trend with $Re_\tau$.';
end
if all(diff(um) < 0)
    t2 = ['The log-region value of $|\overline{u''v''}|/k$ decreases monotonically with $Re_\tau$: ' ...
          '$|\overline{u''v''}|^+ \approx 1 - y/\delta$ is essentially fixed there, while $k^+$ keeps ' ...
          'growing with $Re_\tau$ through the inactive, large-scale contributions to $\overline{u''u''}$ and ' ...
          '$\overline{w''w''}$ that carry no shear stress.'];
elseif all(diff(um) > 0)
    t2 = 'The log-region value of $|\overline{u''v''}|/k$ increases monotonically with $Re_\tau$.';
else
    t2 = 'The log-region value of $|\overline{u''v''}|/k$ shows no monotonic trend with $Re_\tau$.';
end
fprintf(fid, '\\newcommand{\\PeTrend}{%s}\n', t1);
fprintf(fid, '\\newcommand{\\uvkTrend}{%s}\n', t2);
fclose(fid);

fid = fopen(fullfile(outDir, 'p2_table.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
fprintf(fid, '\\begin{tabular}{rcccccc}\n\\toprule\n');
fprintf(fid, [' & & & \\multicolumn{2}{c}{$\\mathcal{P}/\\varepsilon-1$} & ' ...
              '\\multicolumn{2}{c}{$|\\overline{u''v''}|/k$}\\\\\n' ...
              '\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n' ...
              '$Re_\\tau$ & $\\int\\mathcal{P}^+ / \\int\\varepsilon^+$ & log region ($y^+$) & ' ...
              'mean & range & mean & range\\\\\n\\midrule\n']);
for k = 1:nRe2
    s = S2(k);
    fprintf(fid, '%d (%.1f) & %.4f & %.0f--%.0f & $%+.3f$ & $%+.3f$ to $%+.3f$ & %.3f & %.3f--%.3f\\\\\n', ...
        s.ReLab, s.ReTau, s.ratioInt, s.yLo, s.yHi, s.PeMean, s.PeLo, s.PeHi, ...
        s.uvkMean, s.uvkLo, s.uvkHi);
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
fprintf('\nWrote figures, p2_macros.tex and p2_table.tex to %s\n', outDir);

%% Problem 3
% Peak production. Total stress: tau+ = dU+/dy+ - u'v'+ = 1 - y+/Re_tau.
% With S = dU+/dy+ (viscous stress) and T = -u'v'+ (turbulent stress), P+ = S*T.
% Since S, T >= 0: P+ <= (S+T)^2/4 = (1 - y+/Re_tau)^2/4, with equality iff S = T.
% Near the wall at high Re_tau (y+/Re_tau -> 0) this gives P+max -> 1/4 where S = T.
% Data: LM_Channel_{0180,1000,5200}_{mean_prof, vel_fluc_prof, RSTE_k_prof}.*
% Outputs: fig_p3_prod.{pdf,png}, p3_macros.tex, p3_table.tex
% Variables are suffixed with 3 so nothing from Problems 1-2 is overwritten.

% ---------------- settings ----------------
ReNom3 = [180 1000 5200];
xlim3  = [1 300];               % near-wall plotting window, y+

findf = @(Re, tag) dir(fullfile(dataDir, sprintf('LM_Channel_*%d_%s.*', Re, tag)));
loadf = @(fn, ncol) textscan(fileread(fn), repmat('%f ', 1, ncol), 'CommentStyle', '%');
nRe3  = numel(ReNom3);
S3    = struct([]);

% ---------------- load + peak / crossover ----------------
for k = 1:nRe3
    R  = ReNom3(k);
    dM = findf(R, 'mean_prof');  dV = findf(R, 'vel_fluc_prof');  dB = findf(R, 'RSTE_k_prof');
    if isempty(dM) || isempty(dV) || isempty(dB)
        error('Missing mean_prof, vel_fluc_prof or RSTE_k_prof file for Re_tau = %d', R);
    end
    tok   = regexp(dV(1).name, 'LM_Channel_(\d+)_', 'tokens', 'once');
    ReLab = str2double(tok{1});         % nominal Re from the file name (label only)
    Mpr = loadf(fullfile(dataDir, dM(1).name), 6);
    Vfl = loadf(fullfile(dataDir, dV(1).name), 9);
    Bud = loadf(fullfile(dataDir, dB(1).name), 9);

    yd = Vfl{1}; yp = Vfl{2};
    ReTau = yp(end)/yd(end);
    T  = -Vfl{6};                                     % Reynolds shear stress, -u'v'+
    Sv = interp1(Mpr{2}, Mpr{4}, yp, 'pchip');        % viscous stress, dU+/dy+
    P  = interp1(Bud{2}, Bud{3}, yp, 'pchip');        % production, budget file
    tau = 1 - yp/ReTau;

    totErr = max(abs(Sv + T - tau));                  % check of eq. (3)
    Perr   = max(abs(P - Sv.*T))/max(P);              % P column vs S*T

    m = yp > 0;  yp = yp(m); Sv = Sv(m); T = T(m); P = P(m);

    % fine grid in ln(y+) for the peak and the S = T crossover. Cubic spline, not
    % pchip: pchip forces zero slope at any data point that is a local extremum,
    % which pins the interpolated peak of P+ to a DNS grid point.
    yf = logspace(0, log10(min(100, 0.5*ReTau)), 4000)';
    Pf = interp1(log(yp), P,  log(yf), 'spline');
    Sf = interp1(log(yp), Sv, log(yf), 'spline');
    Tf = interp1(log(yp), T,  log(yf), 'spline');
    [Pmax, i] = max(Pf);  yPk = yf(i);
    dST = Sf - Tf;
    j   = find(dST(1:end-1) > 0 & dST(2:end) <= 0, 1);
    yX  = exp(interp1(dST(j:j+1), log(yf(j:j+1)), 0));
    SX  = interp1(log(yf), Sf, log(yX));
    PX  = interp1(log(yf), Pf, log(yX));
    bnd = (1 - yPk/ReTau)^2/4;                        % finite-Re upper bound at the peak

    S3(k).ReNom = R; S3(k).ReLab = ReLab; S3(k).ReTau = ReTau;
    S3(k).yp = yp; S3(k).Sv = Sv; S3(k).T = T; S3(k).P = P;
    S3(k).Pmax = Pmax; S3(k).yPk = yPk; S3(k).yX = yX; S3(k).SX = SX; S3(k).PX = PX;
    S3(k).bnd = bnd; S3(k).yRat = yPk/ReTau;
    S3(k).totErr = totErr; S3(k).Perr = Perr;
end

% ---------------- print summary ----------------
fprintf('\nProblem 3: peak production vs. S = T crossover\n');
fprintf('%6s %9s %8s %8s %10s %8s %8s %8s %10s %9s %9s\n', 'Re', 'Re_tau', 'y+_peak', 'P+max', ...
        '(1-y/d)^2/4', 'y+_X', 'S=T at X', 'P+ at X', 'y_pk/Re', 'tau err', 'P err');
for k = 1:nRe3
    s = S3(k);
    fprintf('%6d %9.3f %8.2f %8.4f %10.4f %8.2f %8.4f %8.4f %10.4f %9.1e %9.1e\n', ...
        s.ReLab, s.ReTau, s.yPk, s.Pmax, s.bnd, s.yX, s.SX, s.PX, s.yRat, s.totErr, s.Perr);
end

% ---------------- figure: P+, dU+/dy+, -u'v'+ near the wall ----------------
fh = figure('Units', 'inches', 'Position', [1 1 8.5 5]); paper(fh, 8.5, 5);
hold on; box on;
for k = 1:nRe3
    s = S3(k); c = cols(k,:);
    semilogx(s.yp, s.P,  '-',  'Color', c, 'LineWidth', 1.8);
    semilogx(s.yp, s.Sv, '--', 'Color', c, 'LineWidth', 1.3);
    semilogx(s.yp, s.T,  '-.', 'Color', c, 'LineWidth', 1.3);
    semilogx(s.yPk, s.Pmax, 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6);
    semilogx(s.yX,  s.SX,   's', 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.2);
end
semilogx(xlim3, [0.25 0.25], ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0);
semilogx(xlim3, [0.5 0.5],   ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0);
% legend: line style = quantity, color = Re
hq = zeros(1, 3 + nRe3 + 2);
hq(1) = semilogx(NaN, NaN, 'k-',  'LineWidth', 1.8);
hq(2) = semilogx(NaN, NaN, 'k--', 'LineWidth', 1.3);
hq(3) = semilogx(NaN, NaN, 'k-.', 'LineWidth', 1.3);
for k = 1:nRe3
    hq(3+k) = semilogx(NaN, NaN, '-', 'Color', cols(k,:), 'LineWidth', 4);
end
hq(end-1) = semilogx(NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
hq(end)   = semilogx(NaN, NaN, 'ks', 'MarkerFaceColor', 'w', 'MarkerSize', 7);
lab3 = [{'$\mathcal{P}^+$', '$d\bar{u}^+/dy^+$', '$-\overline{u''v''}^+$'}, ...
        arrayfun(@(s) sprintf('$Re_\\tau = %d$', s.ReLab), S3, 'UniformOutput', false), ...
        {'peak $\mathcal{P}^+$', 'viscous $=$ turbulent'}];
set(gca, 'XScale', 'log', 'FontSize', 11); xlim(xlim3); ylim([0 1]);
xlabel('$y^+$', 'Interpreter', 'latex');
ylabel('stress, production (viscous units)', 'Interpreter', 'latex');
legend(hq, lab3, 'Interpreter', 'latex', 'Location', 'eastoutside', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p3_prod.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p3_prod.png'));

% ---------------- LaTeX snippets ----------------
fid = fopen(fullfile(outDir, 'p3_macros.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
for k = 1:nRe3
    s = S3(k); L = char('A' + k - 1);        % A = 180, B = 1000, C = 5200
    fprintf(fid, '\\newcommand{\\qReTau%s}{%.3f}\n', L, s.ReTau);
    fprintf(fid, '\\newcommand{\\qReLab%s}{%d}\n',   L, s.ReLab);
    fprintf(fid, '\\newcommand{\\qyPk%s}{%.1f}\n',   L, s.yPk);
    fprintf(fid, '\\newcommand{\\qPmax%s}{%.4f}\n',  L, s.Pmax);
    fprintf(fid, '\\newcommand{\\qBnd%s}{%.4f}\n',   L, s.bnd);
    fprintf(fid, '\\newcommand{\\qyX%s}{%.1f}\n',    L, s.yX);
    fprintf(fid, '\\newcommand{\\qSX%s}{%.3f}\n',    L, s.SX);
    fprintf(fid, '\\newcommand{\\qPX%s}{%.4f}\n',    L, s.PX);
    fprintf(fid, '\\newcommand{\\qyRat%s}{%.4f}\n',  L, s.yRat);
    ex = floor(log10(s.totErr));
    fprintf(fid, '\\newcommand{\\qTotErr%s}{%.0f\\times 10^{%d}}\n', L, s.totErr/10^ex, ex);
end
% data-driven sentences on the location and value of the peak
gap = [S3.yX] - [S3.yPk];  pk = [S3.Pmax];  bd = [S3.bnd];
if all(gap > 0) && all(diff(gap) < 0)
    t1 = ['In every case the peak lies slightly wall-ward of the crossover, and the gap shrinks ' ...
          'as $Re_\tau$ grows, as the finite-$Re_\tau$ analysis predicts.'];
elseif all(gap > 0)
    t1 = 'In every case the peak lies slightly wall-ward of the crossover, as the finite-$Re_\tau$ analysis predicts.';
else
    t1 = 'The peak and the crossover coincide to within the resolution of the DNS grid.';
end
if all(diff(pk) > 0) && all(pk <= bd + 1e-4)
    t2 = ['$\mathcal{P}^+_{max}$ increases toward $1/4$ with $Re_\tau$ and stays at or below the bound ' ...
          '$(1-y^+_{\mathcal{P}}/Re_\tau)^2/4$ in every case.'];
elseif all(pk <= bd + 1e-4)
    t2 = '$\mathcal{P}^+_{max}$ stays at or below the bound $(1-y^+_{\mathcal{P}}/Re_\tau)^2/4$ in every case.';
else
    t2 = '$\mathcal{P}^+_{max}$ exceeds the bound in at least one case; check the data files.';
end
fprintf(fid, '\\newcommand{\\qOrder}{%s}\n', t1);
fprintf(fid, '\\newcommand{\\qValue}{%s}\n', t2);
fclose(fid);

fid = fopen(fullfile(outDir, 'p3_table.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
fprintf(fid, '\\begin{tabular}{rcccccc}\n\\toprule\n');
fprintf(fid, ['$Re_\\tau$ & $y^+_{\\mathcal{P}}$ & $y^+_{\\mathcal{P}}/Re_\\tau$ & $\\mathcal{P}^+_{max}$ & ' ...
              '$(1-y^+_{\\mathcal{P}}/Re_\\tau)^2/4$ & $y^+_\\times$ & $\\mathcal{P}^+(y^+_\\times)$\\\\\n\\midrule\n']);
for k = 1:nRe3
    s = S3(k);
    fprintf(fid, '%d (%.1f) & %.1f & %.4f & %.4f & %.4f & %.1f & %.4f\\\\\n', ...
        s.ReLab, s.ReTau, s.yPk, s.yRat, s.Pmax, s.bnd, s.yX, s.PX);
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
fprintf('\nWrote fig_p3_prod, p3_macros.tex and p3_table.tex to %s\n', outDir);

%% Problem 4
% Kolmogorov scale. eta+ = (eps+)^(-1/4), eta/delta = eta+/Re_tau.
% Log region: P ~ eps, -u'v'+ ~ 1, dU+/dy+ = 1/(kappa y+)  =>  eps+ ~ 1/(kappa y+),
% eta+ ~ (kappa y+)^(1/4).
% Grid estimate with cubic cells of side eta(y):
%   N = 2 Lx Lz int_0^delta dy/eta^3 = (2 Re_tau^3 Lx Lz/delta^2) int_0^1 (eps+)^(3/4) d(y/delta)
% Data: LM_Channel_5200_RSTE_k_prof.* (Viscous_Dissipation column)
% Outputs: fig_p4_eta_outer.{pdf,png}, fig_p4_eta_inner.{pdf,png}, p4_macros.tex
% Variables are suffixed with 4 so nothing from Problems 1-3 is overwritten.

% ---------------- settings ----------------
ReNom4 = 5200;
Lx4 = 8*pi;  Lz4 = 3*pi;        % domain, in units of delta (Ly = 2 delta)
Ndns4 = 10240*1536*7680;        % actual DNS grid
nFit4 = 6;                      % points near y = delta used to extrapolate eps(delta)
yInner4 = 100;                  % report the share of N coming from y+ < yInner4

findf = @(Re, tag) dir(fullfile(dataDir, sprintf('LM_Channel_*%d_%s.*', Re, tag)));
loadf = @(fn, ncol) textscan(fileread(fn), repmat('%f ', 1, ncol), 'CommentStyle', '%');
sci   = @(x) sprintf('%.2f\\times 10^{%d}', x/10^floor(log10(x)), floor(log10(x)));

% kappa and log region: Problem 1 plateau at this Re if available, else defaults
kap4 = 0.384;
if exist('S', 'var') && isfield(S, 'ReNom') && any([S.ReNom] == ReNom4)
    s1 = S([S.ReNom] == ReNom4);
    kap4 = s1.kap;  log4 = [s1.ypLo s1.ypHi];  logSrc4 = 'beta plateau, Problem 1';
else
    log4 = [];  logSrc4 = '3 sqrt(Re_tau) <= y+ <= 0.15 Re_tau';
end

% ---------------- load ----------------
dB = findf(ReNom4, 'RSTE_k_prof');
if isempty(dB), error('Missing RSTE_k_prof file for Re_tau = %d', ReNom4); end
tok    = regexp(dB(1).name, 'LM_Channel_(\d+)_', 'tokens', 'once');
ReLab4 = str2double(tok{1});
Bud    = loadf(fullfile(dataDir, dB(1).name), 9);
yd4 = Bud{1};  yp4 = Bud{2};  ep4 = abs(Bud{8});
ReTau4 = yp4(end)/yd4(end);
if isempty(log4), log4 = [3*sqrt(ReTau4) 0.15*ReTau4]; end

% eps at the centerline: eps is even about y = delta, fit eps = a + b (1 - y/delta)^2
jj    = numel(yd4)-nFit4+1:numel(yd4);
pf    = polyfit((1 - yd4(jj)).^2, ep4(jj), 1);
epCl4 = pf(2);
epW4  = ep4(1);                                  % wall value (first row, y ~ 0)

% Kolmogorov scale
etap4 = ep4.^(-1/4);                             % eta+
etad4 = etap4/ReTau4;                            % eta/delta
etaWp = epW4^(-1/4);   etaClp = epCl4^(-1/4);
ratio4 = etaClp/etaWp;                           % eta(delta)/eta(0) = (eps_w/eps_cl)^(1/4)
[etaMin4, iMin] = min(etap4);  yMin4 = yp4(iMin); % smallest eta and where it occurs

% asymptote in the log region
asym4 = (kap4*yp4).^(1/4);
iL    = yp4 >= log4(1) & yp4 <= log4(2);
dev4  = etap4(iL)./asym4(iL) - 1;
devMax4 = max(abs(dev4));  devMean4 = mean(dev4);
devLo4 = min(dev4);  devHi4 = max(dev4);
% share explained by the total-stress drop alone: eps+ ~ (1 - y/delta)/(kappa y+)
tauEff4 = (1 - log4/ReTau4).^(-1/4) - 1;         % at the lower and upper edge

% ---------------- Part C: grid estimate ----------------
ydI = [yd4; 1];  fI = [ep4; epCl4].^(3/4);       % extend to the centerline
I4  = trapz(ydI, fI);
N4  = 2*ReTau4^3*Lx4*Lz4*I4;                     % delta = 1
Nr4 = N4/Ndns4;
dEq4 = Nr4^(1/3);                                % uniform Delta/eta that would match N_DNS
mIn  = ydI*ReTau4 <= yInner4;
fIn4 = trapz(ydI(mIn), fI(mIn))/I4;              % share of N from y+ < yInner4
dxp4 = Lx4*ReTau4/10240;  dzp4 = Lz4*ReTau4/7680; % DNS spacings in wall units

% ---------------- print summary ----------------
fprintf('\nProblem 4 (Re_tau = %.3f), kappa = %.3f, log region %.0f <= y+ <= %.0f (%s)\n', ...
        ReTau4, kap4, log4(1), log4(2), logSrc4);
fprintf('  eta+ wall = %.3f, eta+ centerline = %.3f, eta(delta)/eta(0) = %.2f\n', etaWp, etaClp, ratio4);
fprintf('  eta/delta wall = %.3e, centerline = %.3e\n', etaWp/ReTau4, etaClp/ReTau4);
fprintf('  smallest eta+ = %.3f at y+ = %.2f\n', etaMin4, yMin4);
fprintf('  eps+ wall = %.4f, eps+ centerline = %.3e (last data point %.3e at y/delta = %.4f)\n', ...
        epW4, epCl4, ep4(end), yd4(end));
fprintf('  log region: eta+/(kappa y+)^(1/4) - 1 mean %+.2f%%, max |dev| %.2f%%\n', 100*devMean4, 100*devMax4);
fprintf('  integral = %.5f, N = %.3e, N_DNS = %.3e, ratio = %.2f, equivalent Delta/eta = %.2f\n', ...
        I4, N4, Ndns4, Nr4, dEq4);
fprintf('  share of N from y+ < %g: %.1f%%; DNS dx+ = %.2f, dz+ = %.2f\n', yInner4, 100*fIn4, dxp4, dzp4);

% ---------------- figures ----------------
% outer view: eta/delta vs y/delta (linear)
fh = figure('Units', 'inches', 'Position', [1 1 6.5 4.5]); paper(fh, 6.5, 4.5);
hold on; box on;
plot(yd4, etad4, 'k-', 'LineWidth', 1.6);
plot(1, etaClp/ReTau4, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 6);
set(gca, 'FontSize', 11); xlim([0 1]); ylim([0 1.1*etaClp/ReTau4]);
xlabel('$y/\delta$', 'Interpreter', 'latex');
ylabel('$\eta/\delta$', 'Interpreter', 'latex');
title(sprintf('$Re_\\tau = %d$', ReLab4), 'Interpreter', 'latex');
legend({'DNS', 'centerline (extrapolated)'}, 'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p4_eta_outer.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p4_eta_outer.png'));

% inner view: eta+ vs y+ (log-log) with the log-region asymptote
fh = figure('Units', 'inches', 'Position', [1 1 6.5 4.5]); paper(fh, 6.5, 4.5);
hold on; box on;
m4 = yp4 > 0;
h1 = loglog(yp4(m4), etap4(m4), 'k-', 'LineWidth', 1.6);
ya = logspace(0, log10(ReTau4), 200);
h2 = loglog(ya, (kap4*ya).^(1/4), 'r--', 'LineWidth', 1.3);
loglog(yp4(iL), etap4(iL), 'k-', 'LineWidth', 4.5);
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11);
xlim([0.1 ReTau4]); ylim([0.7*min(etap4) 1.5*max(etap4)]);
xlabel('$y^+$', 'Interpreter', 'latex');
ylabel('$\eta^+$', 'Interpreter', 'latex');
title(sprintf('$Re_\\tau = %d$', ReLab4), 'Interpreter', 'latex');
legend([h1 h2], {'DNS (thick: log-law region)', sprintf('$(\\kappa y^+)^{1/4}$, $\\kappa = %.3f$', kap4)}, ...
       'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 10);
savefig_pdf(fh, fullfile(outDir, 'fig_p4_eta_inner.pdf'));
savefig_png(fh, fullfile(outDir, 'fig_p4_eta_inner.png'));

% ---------------- LaTeX snippets ----------------
fid = fopen(fullfile(outDir, 'p4_macros.tex'), 'w');
fprintf(fid, '%% generated by hw5.m -- do not edit by hand\n');
fprintf(fid, '\\newcommand{\\fReTau}{%.3f}\n', ReTau4);
fprintf(fid, '\\newcommand{\\fKap}{%.3f}\n', kap4);
fprintf(fid, '\\newcommand{\\fLogLo}{%.0f}\n', log4(1));
fprintf(fid, '\\newcommand{\\fLogHi}{%.0f}\n', log4(2));
fprintf(fid, '\\newcommand{\\fEpsW}{%.4f}\n', epW4);
fprintf(fid, '\\newcommand{\\fEpsCl}{%s}\n', sci(epCl4));
fprintf(fid, '\\newcommand{\\fEtaW}{%.2f}\n', etaWp);
fprintf(fid, '\\newcommand{\\fEtaCl}{%.2f}\n', etaClp);
fprintf(fid, '\\newcommand{\\fEtaDW}{%s}\n', sci(etaWp/ReTau4));
fprintf(fid, '\\newcommand{\\fEtaDCl}{%s}\n', sci(etaClp/ReTau4));
fprintf(fid, '\\newcommand{\\fRatio}{%.2f}\n', ratio4);
fprintf(fid, '\\newcommand{\\fEtaMin}{%.2f}\n', etaMin4);
fprintf(fid, '\\newcommand{\\fYmin}{%.1f}\n', yMin4);
if yMin4 < 1
    tm = 'The smallest eddies are at the wall itself.';
else
    tm = sprintf(['The smallest eddies are not exactly at the wall but at $y^+ \\approx %.1f$, where ' ...
                  '$\\eta^+ = %.2f$, %.0f\\%% below the wall value: the dissipation has a local ' ...
                  'maximum there.'], yMin4, etaMin4, 100*(1 - etaMin4/etaWp));
end
fprintf(fid, '\\newcommand{\\fMinSentence}{%s}\n', tm);
fprintf(fid, '\\newcommand{\\fDevMean}{%+.1f}\n', 100*devMean4);
fprintf(fid, '\\newcommand{\\fDevMax}{%.1f}\n', 100*devMax4);
fprintf(fid, '\\newcommand{\\fInt}{%s}\n', sci(I4));
fprintf(fid, '\\newcommand{\\fN}{%s}\n', sci(N4));
fprintf(fid, '\\newcommand{\\fNdns}{%s}\n', sci(Ndns4));
fprintf(fid, '\\newcommand{\\fNratio}{%.1f}\n', Nr4);
fprintf(fid, '\\newcommand{\\fDeq}{%.1f}\n', dEq4);
fprintf(fid, '\\newcommand{\\fYin}{%g}\n', yInner4);
fprintf(fid, '\\newcommand{\\fFracIn}{%.0f}\n', 100*fIn4);
fprintf(fid, '\\newcommand{\\fDxp}{%.1f}\n', dxp4);
fprintf(fid, '\\newcommand{\\fDzp}{%.1f}\n', dzp4);
fprintf(fid, '\\newcommand{\\fDxEtaW}{%.1f}\n', dxp4/etaWp);
fprintf(fid, '\\newcommand{\\fDxEtaCl}{%.1f}\n', dxp4/etaClp);
fprintf(fid, '\\newcommand{\\fDzEtaW}{%.1f}\n', dzp4/etaWp);
fprintf(fid, '\\newcommand{\\fDzEtaCl}{%.1f}\n', dzp4/etaClp);
if devLo4 > 0
    v4 = sprintf(['The DNS $\\eta^+$ lies above the asymptote throughout the log-law region, by ' ...
                  '$%+.1f$ to $%+.1f$\\%% (mean $%+.1f$\\%%): the asymptote captures the $y^{+1/4}$ growth, ' ...
                  'with a small systematic offset.'], 100*devLo4, 100*devHi4, 100*devMean4);
elseif devHi4 < 0
    v4 = sprintf(['The DNS $\\eta^+$ lies below the asymptote throughout the log-law region, by ' ...
                  '$%+.1f$ to $%+.1f$\\%% (mean $%+.1f$\\%%).'], 100*devHi4, 100*devLo4, 100*devMean4);
else
    v4 = sprintf(['The DNS $\\eta^+$ crosses the asymptote in the log-law region; the deviation ranges ' ...
                  'from $%+.1f$ to $%+.1f$\\%% (mean $%+.1f$\\%%).'], 100*devLo4, 100*devHi4, 100*devMean4);
end
fprintf(fid, '\\newcommand{\\fTauEffLo}{%.1f}\n', 100*tauEff4(1));
fprintf(fid, '\\newcommand{\\fTauEffHi}{%.1f}\n', 100*tauEff4(2));
fprintf(fid, '\\newcommand{\\fTauLo}{%.2f}\n', 1 - log4(2)/ReTau4);
fprintf(fid, '\\newcommand{\\fTauHi}{%.2f}\n', 1 - log4(1)/ReTau4);
fprintf(fid, '\\newcommand{\\fAsymVerdict}{%s}\n', v4);
fclose(fid);
fprintf('\nWrote fig_p4_eta_outer, fig_p4_eta_inner and p4_macros.tex to %s\n', outDir);
