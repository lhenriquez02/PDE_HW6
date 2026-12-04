
clear;
clc;
close all;

Nmax = 5;
levels = 0:Nmax;
epsilon = 10^(-8);

h_mesh = zeros(length(levels),1);
Error = zeros(length(levels),1);
Nv = zeros(length(levels),1);
Nt = zeros(length(levels),1);

scriptDir = fileparts(mfilename('fullpath'));
outDir = fullfile(scriptDir, '..', 'Graphics');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

for N = levels

    idx = N + 1;

    [V,T] = icosphere(N);

    Nv(idx) = size(V,1);
    Nt(idx) = size(T,1);

    E1 = V(T(:,3),:) - V(T(:,2),:);
    E2 = V(T(:,1),:) - V(T(:,3),:);
    E3 = V(T(:,2),:) - V(T(:,1),:);

    edge_lengths = [vecnorm(E1,2,2);
                    vecnorm(E2,2,2);
                    vecnorm(E3,2,2)];

    h_mesh(idx) = min(edge_lengths);

    [S,M] = get_FEM_Mats(V,T);

    u_exact = V(:,3);
    f = -2 * V(:,3);

    b = -M*f;

    A = S + epsilon*speye(size(S,1));

    u_FEM = A\b;

    e = u_exact - u_FEM;
    Error(idx) = sqrt(e.'*M*e);

    fprintf(['N = %d, Vertices = %6d, ', ...
             'h = %.6e, Error = %.6e\n'], ...
             N,Nv(idx),h_mesh(idx),Error(idx));

end

rates = log(Error(1:end-1)./Error(2:end)) ./ ...
        log(h_mesh(1:end-1)./h_mesh(2:end));

results = table(levels.',Nv,Nt,h_mesh,Error,[NaN;rates], ...
    'VariableNames',{'N','Vertices','Triangles', ...
                     'h','L2_Error','Order'});

disp(results);

p = polyfit(log(h_mesh(2:end)),log(Error(2:end)),1);

fprintf('\nEstimated convergence order: %.4f\n',p(1));

%% Plot 1: Convergence study
% Style follows the MATH550 textbook, "How to Visually Communicate":
%   - data plotted as large, differentiable symbols (curves = theory only)
%   - reference convergence line in black, labeled directly on the plot
%   - log-log axes to reveal power-law behavior
%   - large LaTeX (Latin Modern) fonts matching the document body
%   - colorblind-safe, grayscale-safe colors

fs = 28;  % font size variable used throughout

% Book palette (contrast-safe under protanopia and grayscale)
teal        = [ 67 179 174]/255;  % marker edge / data line
lightgreen  = [136 216 192]/255;  % marker face
lightmagenta= [198  97 166]/255;  % marker face (2nd series)
magenta     = [202  44 146]/255;  % marker edge (2nd series)

fig = figure( ...
    "Theme", "light", ...               % plot light even in dark mode
    'Color','w', ...                    % white background
    'Position', [100, 100, 1300, 900]);

hold on

% Data: symbols for the discrete FEM error data
loglog(h_mesh, Error, '-o', ...
    'Color', teal, ...
    'LineWidth', 2, ...
    'MarkerSize', 16, ...
    'MarkerEdgeColor', teal, ...
    'MarkerFaceColor', lightgreen, ...
    'DisplayName', 'FEM error')

% Second-order reference line: theory -> plain black curve, no legend entry
reference = Error(end)*(h_mesh/h_mesh(end)).^2;

loglog(h_mesh, reference, '--', ...
    'Color', 'black', ...
    'LineWidth', 3, ...
    'HandleVisibility', 'off')

% Label the reference slope directly on the plot
x_lab = sqrt(h_mesh(1)*h_mesh(end));                 % midpoint in log space
y_lab = Error(end)*(x_lab/h_mesh(end)).^2;           % on the reference line
text(1.25*x_lab, 0.45*y_lab, '$O(h^2)$', ...
    'Interpreter', 'latex', ...
    'FontSize', 0.75*fs, ...
    'HorizontalAlignment', 'left')

ax = gca;
set(ax, ...
    'XScale', 'log', ...              % log-log axes
    'YScale', 'log', ...
    'LineWidth', 3, ...               % axes line width
    'FontSize', fs, ...
    'TickLabelInterpreter', 'latex', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'Color', 'w', ...                 % white axes background
    'Layer', 'top');

grid on
box on

xlabel('Minimum edge length $h$', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

ylabel('$\|u_{\mathrm{exact}}-u_h\|_{L^2}$', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

legend('FontSize', 0.75*fs, ...
    'Location', 'northwest', ...
    'Interpreter', 'latex');

title('FEM Convergence on the Unit Sphere', ...
    'Interpreter', 'latex', ...
    'FontSize', fs);

hold off

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_convergence.pdf'), ...
    'ContentType', 'vector');

%% Plot 2: Numerical solution
% Signed field -> diverging colormap (book: cmocean 'curl' style,
% blue-white-red, accessible in protanopia and grayscale)

fs3 = 0.8*fs;  % shrink fonts for the 3D views (book convention)

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1200, 900]);

trisurf(T, V(:,1), V(:,2), V(:,3), u_FEM, ...
    'EdgeColor', 'none');

axis equal;
view(3);
grid on;

xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs3);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', fs3);
zlabel('$z$', 'Interpreter', 'latex', 'FontSize', fs3);

ax = gca;
set(ax, 'FontSize', fs3, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

xlim([-1, 1]);
ylim([-1, 1]);
zlim([-1, 1]);

colormap(curlMap(256));
cb = colorbar('TickLabelInterpreter', 'latex', 'FontSize', fs3);
clim([-1, 1]);
ylabel(cb, '$u_h$', 'Interpreter', 'latex', 'FontSize', fs3);

title('Numerical FEM Solution', ...
    'Interpreter', 'latex', ...
    'FontSize', fs3);

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_solution.pdf'), ...
    'Resolution', 300);

%% Plot 3: Exact solution

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1200, 900]);

trisurf(T, V(:,1), V(:,2), V(:,3), u_exact, ...
    'EdgeColor', 'none');

axis equal;
view(3);
grid on;

xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs3);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', fs3);
zlabel('$z$', 'Interpreter', 'latex', 'FontSize', fs3);

ax = gca;
set(ax, 'FontSize', fs3, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

xlim([-1, 1]);
ylim([-1, 1]);
zlim([-1, 1]);

colormap(curlMap(256));
cb = colorbar('TickLabelInterpreter', 'latex', 'FontSize', fs3);
clim([-1, 1]);
ylabel(cb, '$u_{\mathrm{exact}}$', 'Interpreter', 'latex', 'FontSize', fs3);

title('Exact Solution', ...
    'Interpreter', 'latex', ...
    'FontSize', fs3);

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_exact.pdf'), ...
    'Resolution', 300);

%% Plot 4: Pointwise absolute error
% Non-negative field -> sequential colormap (book: cmocean 'blues' style,
% dark blue to white, accessible in protanopia and grayscale)

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1200, 900]);

trisurf(T, V(:,1), V(:,2), V(:,3), abs(e), ...
    'EdgeColor', 'none');

axis equal;
view(3);
grid on;

xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs3);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', fs3);
zlabel('$z$', 'Interpreter', 'latex', 'FontSize', fs3);

ax = gca;
set(ax, 'FontSize', fs3, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

xlim([-1, 1]);
ylim([-1, 1]);
zlim([-1, 1]);

colormap(bluesMap(256));
cb = colorbar('TickLabelInterpreter', 'latex', 'FontSize', fs3);
clim([0, max(abs(e))]);
ylabel(cb, '$|u_{\mathrm{exact}}-u_h|$', 'Interpreter', 'latex', 'FontSize', fs3);

title('Pointwise Absolute Error', ...
    'Interpreter', 'latex', ...
    'FontSize', fs3);

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_error.pdf'), ...
    'Resolution', 300);

%% Plot 5: Deformed sphere

% Radial deformation using the numerical solution
V_deformed = abs(u_FEM).*V;

fig = figure( ...
    "Theme", "light", ...
    'Color','w', ...
    'Position', [100, 100, 1200, 900]);

trisurf(T, ...
    V_deformed(:,1), ...
    V_deformed(:,2), ...
    V_deformed(:,3), ...
    u_FEM, ...
    'EdgeColor', 'none');

axis equal;
view(3);
grid on;

xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs3);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', fs3);
zlabel('$z$', 'Interpreter', 'latex', 'FontSize', fs3);

ax = gca;
set(ax, 'FontSize', fs3, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.2, ...
        'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

xlim([-1, 1]);
ylim([-1, 1]);
zlim([-1, 1]);

colormap(curlMap(256));
cb = colorbar('TickLabelInterpreter', 'latex', 'FontSize', fs3);
clim([-1, 1]);
ylabel(cb, '$u_h$', 'Interpreter', 'latex', 'FontSize', fs3);

title('Radial Visualization of FEM Solution', ...
    'Interpreter', 'latex', ...
    'FontSize', fs3);

drawnow; exportgraphics(fig, fullfile(outDir,'problem1_deformed.pdf'), ...
    'Resolution', 300);

one = ones(size(V,1),1);

fprintf('\nMatrix diagnostics:\n');

fprintf('Stiffness symmetry error: %.4e\n', ...
    norm(S-S.','fro'));

fprintf('Mass symmetry error: %.4e\n', ...
    norm(M-M.','fro'));

fprintf('Stiffness nullspace error: %.4e\n', ...
    norm(S*one,inf));

fprintf('Approximate sphere area: %.8f\n', ...
    one.'*M*one);

fprintf('Exact sphere area: %.8f\n',4*pi);

fprintf('Compatibility condition: %.4e\n', ...
    one.'*M*f);

fprintf('Mean integral of solution: %.4e\n', ...
    one.'*M*u_FEM);

%% Local colormap helpers
% Self-contained approximations of the cmocean maps recommended by the
% textbook (sequential 'blues', diverging 'curl'). If the cmap repository
% (https://github.com/callumroll/cmap) is on the MATLAB path, replace
% bluesMap(256)/curlMap(256) with blues(256)/curl(256).

function map = bluesMap(n)
% Sequential map: dark navy -> white (cmocean 'blues'-style)
A = [0.033 0.102 0.322;    % dark navy
     0.129 0.282 0.533;    % navy blue
     0.263 0.471 0.706;    % medium blue
     0.478 0.678 0.851;    % light blue
     0.729 0.858 0.929;    % pale blue
     0.969 0.976 0.988];   % near white
x  = linspace(0, 1, size(A,1));
map = interp1(x, A, linspace(0, 1, n));
end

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
