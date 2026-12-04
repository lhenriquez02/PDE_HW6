
clear;
clc;
close all;

%% Parameters

N = 4;
lmax = 4;
k = (lmax+1)^2;

scriptDir = fileparts(mfilename('fullpath'));
outDir = fullfile(scriptDir, '..', 'Graphics');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% Generate mesh and FEM matrices

[V,T] = icosphere(N);

Nv = size(V,1);
Nt = size(T,1);

[S,M] = get_FEM_Mats(V,T);

fprintf('Number of vertices:  %d\n',Nv);
fprintf('Number of triangles: %d\n',Nt);

%% Solve generalized eigenvalue problem

opts.tol = 1e-10;
opts.maxit = 2000;

sigma = -1e-6;

[U,D] = eigs(S,M,k,sigma,opts);

lambda = diag(D);

[lambda,idx] = sort(lambda,'ascend');

U = U(:,idx);

%% Normalize eigenvectors in the M-inner product

for j = 1:k

    U(:,j) = U(:,j)/sqrt(U(:,j)'*M*U(:,j));

end

%% Construct exact eigenvalues

lambda_exact = zeros(k,1);
degree = zeros(k,1);

idx = 1;

for ell = 0:lmax

    multiplicity = 2*ell+1;

    indices = idx:(idx+multiplicity-1);

    lambda_exact(indices) = ell*(ell+1);

    degree(indices) = ell;

    idx = idx+multiplicity;

end

%% Compare numerical and exact eigenvalues

abs_error = abs(lambda-lambda_exact);

results = table((1:k)',degree,lambda, ...
    lambda_exact,abs_error, ...
    'VariableNames',{'Index','Degree', ...
    'Numerical','Exact','AbsoluteError'});

disp(results);

%% Plot 1: Radially deformed eigenfunctions
% Style follows the MATH550 textbook, "How to Visually Communicate":
%   - large LaTeX (Latin Modern) fonts matching the document body
%   - signed field -> diverging colormap (book: cmocean 'curl' style,
%     blue-white-red, accessible in protanopia and grayscale)

fs = 28;  % font size variable used throughout

fsTile = 0.45*fs; % per-tile fonts for the 4x4 layout (book: shrink for 3D)
fsSG = 0.6*fs;   % super-title font

num_modes = min(16,k);

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1300, 1100]);

tiledlayout(4,4, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for j = 1:num_modes

    nexttile;

    % Extract j-th eigenvector
    u = U(:,j);

    % Normalize for visualization
    u_plot = u/max(abs(u));

    % Radial deformation
    V_deformed = abs(u_plot).*V;

    % Plot eigenfunction
    trisurf(T, ...
        V_deformed(:,1), ...
        V_deformed(:,2), ...
        V_deformed(:,3), ...
        u_plot, ...
        'EdgeColor','none', ...
        'FaceColor','interp');

    axis equal;
    axis on;

    xlim([-1 1]);
    ylim([-1 1]);
    zlim([-1 1]);

    view(35,25);

    ax_tile = gca;
    set(ax_tile, ...
        'FontSize', fsTile, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

    clim([-1 1]);

    camlight headlight;
    lighting gouraud;

    title(sprintf('$\\ell=%d,\\;\\lambda_h=%.4f$', ...
        degree(j),lambda(j)), ...
        'Interpreter','latex', ...
        'FontSize',fsTile);

end

colormap(curlMap(256));

cb = colorbar;
cb.Layout.Tile = 'east';
cb.TickLabelInterpreter = 'latex';
cb.FontSize = fsTile;
cb.Label.String = '$u_h/\|u_h\|_{\infty}$';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = fsTile;

sgtitle('Discrete Spherical Harmonics', ...
    'Interpreter','latex', ...
    'FontSize',fsSG);

drawnow; exportgraphics(fig, ...
    fullfile(outDir,'problem2_eigenfunctions_deformed.pdf'), ...
    'Resolution', 300);

%% Plot 2: Eigenfunctions on the unit sphere

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1300, 1100]);

tiledlayout(4,4, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for j = 1:num_modes

    nexttile;

    u = U(:,j);
    u_plot = u/max(abs(u));

    trisurf(T,V(:,1),V(:,2),V(:,3), ...
        u_plot, ...
        'EdgeColor','none', ...
        'FaceColor','interp');

    axis equal;
    axis on;

    xlim([-1 1]);
    ylim([-1 1]);
    zlim([-1 1]);

    view(35,25);

    ax_tile = gca;
    set(ax_tile, ...
        'FontSize', fsTile, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

    clim([-1 1]);

    camlight headlight;
    lighting gouraud;

    title(sprintf('$\\ell=%d,\\;\\lambda_h=%.4f$', ...
        degree(j),lambda(j)), ...
        'Interpreter','latex', ...
        'FontSize',fsTile);

end

colormap(curlMap(256));

cb = colorbar;
cb.Layout.Tile = 'east';
cb.TickLabelInterpreter = 'latex';
cb.FontSize = fsTile;
cb.Label.String = '$u_h/\|u_h\|_{\infty}$';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = fsTile;

sgtitle('Eigenfunctions on the Unit Sphere', ...
    'Interpreter','latex', ...
    'FontSize',fsSG);

drawnow; exportgraphics(fig, ...
    fullfile(outDir,'problem2_eigenfunctions.pdf'), ...
    'Resolution', 300);

%% Verify M-orthogonality

G = U'*M*U;

orthogonality_error = norm(G-eye(k),'fro');

fprintf('\nM-orthogonality error: %.6e\n', ...
    orthogonality_error);

%% Verify eigenvalue residuals

residuals = zeros(k,1);

for j = 1:k

    residuals(j) = norm( ...
        S*U(:,j)-lambda(j)*M*U(:,j),2);

end

fprintf('Maximum eigenpair residual: %.6e\n', ...
    max(residuals));

%% Plot 3: Eigenvalue convergence study

levels = 0:5;

degrees = 1:3;

h_mesh = zeros(length(levels),1);

Error = NaN(length(levels),length(degrees));

for n = 1:length(levels)

    Nref = levels(n);

    [Vr,Tr] = icosphere(Nref);

    [Sr,Mr] = get_FEM_Mats(Vr,Tr);

    E1 = Vr(Tr(:,3),:)-Vr(Tr(:,2),:);
    E2 = Vr(Tr(:,1),:)-Vr(Tr(:,3),:);
    E3 = Vr(Tr(:,2),:)-Vr(Tr(:,1),:);

    edge_lengths = [vecnorm(E1,2,2);
                    vecnorm(E2,2,2);
                    vecnorm(E3,2,2)];

    h_mesh(n) = min(edge_lengths);

    Nvr = size(Vr,1);

    kr = min(40,Nvr-2);

    if Nvr <= 100

        [~,Dr] = eig(full(Sr),full(Mr));

    else

        opts.p = min(Nvr,max(4*kr,80));

        sigma = -1;

        [~,Dr,flag] = eigs(Sr,Mr,kr,sigma,opts);

        if flag ~= 0
            warning('Eigensolver did not fully converge.');
        end

    end

    lambda_r = sort(diag(Dr),'ascend');

    for q = 1:length(degrees)

        ell = degrees(q);

        first = ell^2+1;
        last = (ell+1)^2;

        if last <= length(lambda_r)

            exact = ell*(ell+1);

            Error(n,q) = max(abs( ...
                lambda_r(first:last)-exact));

        end

    end

end

%% Plot convergence curves
% Style follows the MATH550 textbook, "How to Visually Communicate":
%   - data plotted as large, differentiable symbols (curves = theory only)
%   - reference convergence line in black, labeled directly on the plot
%   - log-log axes to reveal power-law behavior
%   - large LaTeX (Latin Modern) fonts matching the document body
%   - colorblind-safe, grayscale-safe colors

% Book palette (contrast-safe under protanopia and grayscale)
teal        = [ 67 179 174]/255;  % marker edge / data line (1st series)
lightgreen  = [136 216 192]/255;  % marker face (1st series)
lightmagenta= [198  97 166]/255;  % marker face (2nd series)
magenta     = [202  44 146]/255;  % marker edge (2nd series)
navy        = [  9  26  82]/255;  % marker edge (3rd series)
lightblue   = [122 173 217]/255;  % marker face (3rd series)

marker_specs = { ...
    teal,        lightgreen;      % ell = 1
    magenta,     lightmagenta;    % ell = 2
    navy,        lightblue};      % ell = 3

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1300, 900]);

hold on

for q = 1:length(degrees)

    loglog(h_mesh, Error(:,q), '-o', ...
        'Color', marker_specs{q,1}, ...
        'LineWidth', 2, ...
        'MarkerSize', 16, ...
        'MarkerEdgeColor', marker_specs{q,1}, ...
        'MarkerFaceColor', marker_specs{q,2}, ...
        'DisplayName', sprintf('$\\ell=%d$',degrees(q)));

end

% Second-order reference line: theory -> plain black curve, no legend entry
reference = Error(end,1)*(h_mesh/h_mesh(end)).^2;

loglog(h_mesh, reference, '--', ...
    'Color', 'black', ...
    'LineWidth', 3, ...
    'HandleVisibility', 'off')

% Label the reference slope directly on the plot
x_lab = sqrt(h_mesh(1)*h_mesh(end));                 % midpoint in log space
y_lab = Error(end,1)*(x_lab/h_mesh(end)).^2;         % on the reference line
text(1.25*x_lab, 0.45*y_lab, '$O(h^2)$', ...
    'Interpreter', 'latex', ...
    'FontSize', 0.75*fs, ...
    'HorizontalAlignment', 'left')

ax = gca;
set(ax, ...
    'XScale', 'log', ...              % log-log axes
    'YScale', 'log', ...
    'LineWidth', 3, ...
    'FontSize', fs, ...
    'TickLabelInterpreter', 'latex', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'Color', 'w', ...
    'Layer', 'top');

grid on
box on

xlabel('Minimum edge length $h$', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

ylabel('$\max_{\lambda\in\Lambda_\ell}|\lambda_h-\lambda|$', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

legend('FontSize', 0.75*fs, ...
    'Location', 'northwest', ...
    'Interpreter', 'latex');

title('Convergence of Laplacian Eigenvalues', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

hold off

drawnow; exportgraphics(fig, fullfile(outDir,'problem2_convergence.pdf'), ...
    'ContentType', 'vector');

%% Estimate convergence orders

fprintf('\nEigenvalue convergence orders:\n');

for q = 1:length(degrees)

    valid = isfinite(Error(:,q)) & Error(:,q)>0;

    p = polyfit(log(h_mesh(valid)), ...
        log(Error(valid,q)),1);

    fprintf('Degree %d: %.4f\n',degrees(q),p(1));

end

%% Local colormap helpers
% Self-contained approximation of the cmocean diverging map recommended
% by the textbook. If the cmap repository
% (https://github.com/callumroll/cmap) is on the MATLAB path, replace
% curlMap(256) with curl(256).

function map = curlMap(n)
% Diverging map: deep blue <-> white <-> deep red (cmocean 'curl'-style)
A = [0.020 0.135 0.522;    % deep blue
     0.314 0.549 0.784;    % light blue
     0.898 0.933 0.953;    % near white (center)
     0.937 0.702 0.541;    % light orange
     0.686 0.051 0.110];   % deep red
x  = linspace(0, 1, size(A,1));
map = interp1(x, A, linspace(0, 1, n));
end
