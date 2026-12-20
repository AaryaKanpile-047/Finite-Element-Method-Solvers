function plate_hole_fem()
%PLATE_HOLE_FEM  Finite element analysis of steady heat conduction in a square plate with an insulated hole.
%   Linear triangles, own assembly and solver. Presented as a validation and mesh sensitivity study.
%
%   Problem (lengths scaled by the half-width b = 1): plate -1 <= x,y <= 1, circular hole of radius
%   R = 0.2 at the origin. T = 100 F on x = -1, T = 150 F on x = +1, insulated on y = +-1 and on the hole.
%
%   Part 1  Verification : a 12-node, 12-element mesh solved by the code and by one hand equation.
%   Part 2  Validation   : refined meshes against the series solution of Rao, Rao and Ariman (1971).
%   Part 3  Mesh study   : mesh quality, convergence of temperature and flux at nodes 1-4, observed
%                          order, Richardson extrapolation and grid convergence index.
%
%   Global nodes 1-4 are the same points in every mesh: N1 = (0,1), N2 = (0,0.2), N3 = (0.2,0), N4 = (1,0).
%   Figures are saved to ../results.

    here = fileparts(mfilename('fullpath'));
    outDir = fullfile(here, '..', 'results');
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    info = dir(outDir);  outDir = info(1).folder;
    fprintf('Figures will be saved to: %s\n', outDir);

    %% Settings
    p.a = 1;  p.b = 1;  p.R = 0.2;                % plate half-widths and hole radius
    p.T1 = 150;  p.T2 = 100;                      % right (x = +a) and left (x = -a) edge temperatures (F)
    p.k = 1.0;   p.th = 1.0;                      % conductivity and thickness (both cancel in T)
    p.alpha = [249.9977 24.23894 0.000025 -0.141899 0.000076];   % Rao series coefficients, a/b = 1, R/b = 1/5
    p.pts = [0 1; 0 0.2; 0.2 0; 1 0];             % report nodes N1-N4
    hList = [0.40 0.20 0.10 0.05];                % refined meshes, coarse to fine; the last one is plotted
    nM = numel(hList);
    q0 = p.k*(p.T1 - p.T2)/(2*p.a);               % far-field flux without the hole
    fprintf('Plate %gx%g, hole R = %g | T(x=-1) = %g F, T(x=+1) = %g F | far-field flux %.1f\n\n', ...
        2*p.a, 2*p.b, p.R, p.T2, p.T1, q0);

    %% Part 1: hand-calculation mesh
    fprintf('================ PART 1: VERIFICATION ON THE 12-ELEMENT MESH ================\n');
    [Xh, Ch] = hand_mesh();
    sH = fem_solve(Xh, Ch, p);
    nnH = size(Xh, 1);  neH = size(Ch, 1);
    Kh = full(sH.K);
    fprintf('Nodal temperatures (F):\n'); disp([(1:nnH)' sH.T]);
    fprintf('Element flux q = -k grad T [qx qy]:\n'); disp([(1:neH)' sH.qe]);
    fprintf('Heat balance (sum of nodal heat flows, should be 0): %.2e\n', sum(sH.Q));

    % Hand check by symmetry T(-x,y) = T1 + T2 - T(x,y): T = 125 on x = 0 and T(0.2,0) + T(-0.2,0) = 250,
    % which leaves one unknown, the temperature of hole node (0.2,0), from that node's row of K.
    Tm = (p.T1 + p.T2)/2;
    iR = node_at(Xh, [p.R 0]);  iL = node_at(Xh, [-p.R 0]);
    Ts = sH.T;  Ts(abs(Xh(:, 1)) < 1e-12) = Tm;
    known = setdiff(1:nnH, [iR iL]);
    tHand = -(Kh(iR, known)*Ts(known) + (p.T1 + p.T2)*Kh(iR, iL)) / (Kh(iR, iR) - Kh(iR, iL));
    fprintf('Hand equation: T(0.2,0) = %.4f F | code: %.4f F | difference %.2e\n\n', tHand, sH.T(iR), abs(tHand - sH.T(iR)));

    %% Part 2: refined meshes against the Rao series
    fprintf('================ PART 2: VALIDATION AND MESH SENSITIVITY ================\n');
    M = cell(nM, 1);
    for im = 1:nM
        [Xg, Cg] = grid_mesh(hList(im), p);
        s = fem_solve(Xg, Cg, p);
        v = validate(s, p);
        [minAng, minQ, meanQ] = mesh_quality(s.X, s.conn);
        M{im} = struct('h', hList(im), 's', s, 'v', v, 'nn', size(s.X, 1), 'ne', size(s.conn, 1), ...
                       'minAng', minAng, 'minQ', minQ, 'meanQ', meanQ);
    end
    rmse = cellfun(@(m) m.v.rmse, M).';  emax = cellfun(@(m) m.v.emax, M).';
    fprintf('\n  h      nodes  elems  min angle  min quality  mean quality   RMSE        emax\n');
    for im = 1:nM
        m = M{im};
        fprintf('%5.2f  %6d %6d  %8.1f   %9.3f   %10.3f   %.3e   %.3e\n', m.h, m.nn, m.ne, m.minAng, m.minQ, m.meanQ, m.v.rmse, m.v.emax);
    end
    pFit = polyfit(log(hList), log(rmse.'), 1);
    fprintf('Global order from the RMSE of the normalized temperature (log-log fit): %.2f\n', pFit(1));
    fprintf('Heat balance on the finest mesh (should be 0): %.2e\n', sum(M{nM}.s.Q));

    % Temperature and flux magnitude at nodes 1-4
    Tn = zeros(nM + 1, 4);  Qn = zeros(nM + 1, 4);
    Tn(1, :) = sH.T(1:4).';  Qn(1, :) = hypot(sH.qn(1:4, 1), sH.qn(1:4, 2)).';
    for im = 1:nM
        Tn(im + 1, :) = M{im}.s.T(1:4).';
        Qn(im + 1, :) = hypot(M{im}.s.qn(1:4, 1), M{im}.s.qn(1:4, 2)).';
    end
    Tref = rao_ref(p.pts(:, 1), p.pts(:, 2), p.R, p.alpha).';
    Qref = rao_flux(p.pts(:, 1), p.pts(:, 2), p).';
    rows = [{'hand'}, arrayfun(@(h) sprintf('%.2f', h), hList, 'UniformOutput', false)];
    fprintf('\nTemperature (F) at nodes 1-4\n   mesh      N1        N2        N3        N4\n');
    for i = 1:nM + 1, fprintf('  %-5s  %8.3f  %8.3f  %8.3f  %8.3f\n', rows{i}, Tn(i, :)); end
    fprintf('  Rao    %8.3f  %8.3f  %8.3f  %8.3f\n', Tref);
    fprintf('\nHeat flux magnitude |q| at nodes 1-4 (area-weighted nodal values)\n   mesh      N1        N2        N3        N4\n');
    for i = 1:nM + 1, fprintf('  %-5s  %8.3f  %8.3f  %8.3f  %8.3f\n', rows{i}, Qn(i, :)); end
    fprintf('  Rao    %8.3f  %8.3f  %8.3f  %8.3f   (derivative of the series)\n', Qref);

    %% Part 3: order of accuracy, extrapolation and GCI from the three finest meshes
    fprintf('\n================ PART 3: ORDER, EXTRAPOLATION, GCI (three finest meshes, r = 2) ================\n');
    f = Tn(end-2:end, 3);
    [pObs, fExt, gci] = richardson(f);
    fprintf('Temperature at N3: %.3f, %.3f, %.3f F\n', f);
    fprintf('  observed order p = %.2f, extrapolated T = %.3f F (Rao: %.3f F), GCI(fine) = %.3f %%\n', pObs, fExt, Tref(3), gci);
    for n = [2 3]
        err = abs(Qn(2:end, n).' - Qref(n));
        fprintf('Flux error at N%d: %s | successive orders: %s\n', n, ...
            sprintf('%.2f ', err), sprintf('%.2f ', log2(err(1:end-1)./err(2:end))));
    end
    th = linspace(0, pi, 721);
    qRing = rao_flux(p.R*cos(th), p.R*sin(th), p);
    fprintf('Peak flux on the hole (Rao): %.2f at %.0f deg = %.2f x far-field | finest mesh, max nodal |q| = %.2f (%.2f x)\n', ...
        max(qRing), th(find(qRing == max(qRing), 1))*180/pi, max(qRing)/q0, max(M{nM}.s.qmag), max(M{nM}.s.qmag)/q0);

    %% Figures
    lim = [-1.05 1.05 -1.05 1.05];

    % Hand-calculation mesh: mesh, temperature, heat flux
    qmagH = hypot(sH.qe(:, 1), sH.qe(:, 2));
    cenH = zeros(neH, 2);
    for e = 1:neH, cenH(e, :) = mean(Xh(Ch(e, :), :), 1); end
    figure('Position', [30 100 1500 480]);
    subplot(1, 3, 1);
    patch('Faces', Ch, 'Vertices', Xh, 'FaceColor', 'none', 'EdgeColor', 'k'); hold on
    plot(Xh(:, 1), Xh(:, 2), 'ro', 'MarkerFaceColor', 'r');  label_nodes(Xh, 1:nnH, 0.03);
    for e = 1:neH, text(cenH(e, 1), cenH(e, 2), sprintf('(%d)', e), 'Color', 'b', 'HorizontalAlignment', 'center'); end
    axis equal; axis(lim); box on; xlabel('x'); ylabel('y'); title('Mesh: 12 nodes (red), 12 elements (blue)'); set(gca, 'Color', 'w')
    subplot(1, 3, 2);
    patch('Faces', Ch, 'Vertices', Xh, 'FaceVertexCData', sH.T, 'FaceColor', 'interp', 'EdgeColor', 'k'); hold on
    for i = 1:nnH, text(Xh(i, 1) + 0.03, Xh(i, 2) + 0.05, sprintf('%.1f', sH.T(i)), 'FontWeight', 'bold', 'FontSize', 8); end
    axis equal; axis(lim); box on; colormap(jet); colorbar; xlabel('x'); ylabel('y'); title('Temperature (F)')
    subplot(1, 3, 3);
    patch('Faces', Ch, 'Vertices', Xh, 'FaceVertexCData', qmagH, 'FaceColor', 'flat', 'EdgeColor', 'k'); hold on
    quiver(cenH(:, 1), cenH(:, 2), sH.qe(:, 1), sH.qe(:, 2), 0.6, 'k', 'LineWidth', 1.2);
    axis equal; axis(lim); box on; colormap(jet); colorbar; xlabel('x'); ylabel('y'); title('Heat flux |q| (constant per element)')
    sgtitle('Verification mesh'); save_figure(gcf, fullfile(outDir, 'fem_hand_calculation.png'));

    % Finest mesh: mesh, temperature, heat flux
    K = M{nM}.s;  X = K.X;  conn = K.conn;
    figure('Position', [30 100 1500 480]);
    subplot(1, 3, 1);
    patch('Faces', conn, 'Vertices', X, 'FaceColor', 'none', 'EdgeColor', 'k'); hold on
    plot(X(1:4, 1), X(1:4, 2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);  label_nodes(X, 1:4, 0.03);
    axis equal; axis(lim); box on; xlabel('x'); ylabel('y'); title(sprintf('Mesh: %d nodes, %d elements', size(X, 1), size(conn, 1))); set(gca, 'Color', 'w')
    subplot(1, 3, 2);
    patch('Faces', conn, 'Vertices', X, 'FaceVertexCData', K.T, 'FaceColor', 'interp', 'EdgeColor', 'none');
    axis equal; axis(lim); box on; colormap(jet); colorbar; xlabel('x'); ylabel('y'); title('Temperature (F)')
    subplot(1, 3, 3);
    patch('Faces', conn, 'Vertices', X, 'FaceVertexCData', K.qmag, 'FaceColor', 'interp', 'EdgeColor', 'none'); hold on
    sk = 1:max(1, round(size(X, 1)/400)):size(X, 1);
    quiver(X(sk, 1), X(sk, 2), K.qn(sk, 1), K.qn(sk, 2), 1.2, 'k');
    axis equal; axis(lim); box on; colormap(jet); colorbar; xlabel('x'); ylabel('y'); title('Heat flux magnitude |q| and vectors')
    sgtitle(sprintf('Finest mesh (h = %.2f)', hList(nM))); save_figure(gcf, fullfile(outDir, 'fem_finest_fields.png'));

    % Validation against Rao: hole perimeter, centerline, error along the perimeter
    xh = p.R*cos(th);  yh = p.R*sin(th);
    phiRao = @(x, y) (rao_ref(x, y, p.R, p.alpha) - p.T2)/(p.T1 - p.T2);
    Ff = scatteredInterpolant(X(:, 1), X(:, 2), M{nM}.v.phiF);
    xc = [linspace(-1, -p.R, 60) linspace(p.R, 1, 60)];
    figure('Position', [30 100 1500 460]);
    subplot(1, 3, 1); plot(th*180/pi, phiRao(xh, yh), 'g-', th*180/pi, Ff(xh, yh), 'r--', 'LineWidth', 1.8);
    xlabel('\theta (deg)'); ylabel('\phi = (T - T_2)/(T_1 - T_2)'); legend('Rao series', 'FEM', 'Location', 'northeast'); title('Hole perimeter'); grid on
    subplot(1, 3, 2); plot(xc, phiRao(xc, 0*xc), 'g.', xc, Ff(xc, 0*xc), 'r--', 'LineWidth', 1.8);
    xlabel('x (y = 0)'); ylabel('\phi'); legend('Rao series', 'FEM', 'Location', 'northwest'); title('Centerline'); grid on
    subplot(1, 3, 3); hold on
    cols = lines(nM);
    for im = 1:nM
        Fi = scatteredInterpolant(M{im}.s.X(:, 1), M{im}.s.X(:, 2), M{im}.v.phiF);
        plot(th*180/pi, abs(Fi(xh, yh) - phiRao(xh, yh)), 'Color', cols(im, :), 'LineWidth', 1.5, 'DisplayName', sprintf('h = %.2f', hList(im)));
    end
    set(gca, 'YScale', 'log'); xlabel('\theta (deg)'); ylabel('|\phi_{FEM} - \phi_{Rao}|'); legend('Location', 'best'); title('Error on the hole perimeter'); grid on
    sgtitle('Validation against the Rao series'); save_figure(gcf, fullfile(outDir, 'fem_validation_rao.png'));

    % Mesh sensitivity: global error, T at N3, |q| at N2 and N3
    hv = hList;
    figure('Position', [30 80 1100 800]);
    subplot(2, 2, 1);
    loglog(hv, rmse, 'bo-', hv, emax, 'rs-', 'LineWidth', 1.5); hold on
    loglog(hv, rmse(1)*(hv/hv(1)).^1, 'k:', hv, rmse(1)*(hv/hv(1)).^2, 'k--');
    grid on; xlabel('h_{max}'); ylabel('error in \phi'); legend('RMSE', 'e_{max}', 'slope 1', 'slope 2', 'Location', 'southeast'); title('Global error vs Rao')
    subplot(2, 2, 2); hold on
    plot(hv, Tn(2:end, 3), 'bo-', 'LineWidth', 1.5, 'DisplayName', 'FEM');
    yline(Tref(3), 'g-', 'LineWidth', 1.5, 'DisplayName', 'Rao series');
    yline(fExt, 'r--', 'LineWidth', 1.2, 'DisplayName', 'Richardson extrapolation');
    set(gca, 'XDir', 'reverse'); grid on; xlabel('h_{max}'); ylabel('T at N3 (F)');
    legend('Location', 'southwest'); title('Temperature at N3 (0.2, 0)')
    subplot(2, 2, 3); hold on
    plot(hv, Qn(2:end, 2), 'bo-', 'LineWidth', 1.5, 'DisplayName', 'FEM');
    yline(Qref(2), 'g-', 'LineWidth', 1.5, 'DisplayName', 'Rao series');
    set(gca, 'XDir', 'reverse'); grid on; xlabel('h_{max}'); ylabel('|q| at N2');
    legend('Location', 'southeast'); title('Flux at N2 (0, 0.2), top of the hole')
    subplot(2, 2, 4); hold on
    plot(hv, Qn(2:end, 3), 'bo-', 'LineWidth', 1.5, 'DisplayName', 'FEM');
    yline(Qref(3), 'g-', 'LineWidth', 1.5, 'DisplayName', 'Rao series');
    set(gca, 'XDir', 'reverse'); grid on; xlabel('h_{max}'); ylabel('|q| at N3');
    legend('Location', 'northeast'); title('Flux at N3 (0.2, 0), stagnation point')
    sgtitle('Mesh sensitivity'); save_figure(gcf, fullfile(outDir, 'fem_mesh_sensitivity.png'));
end

%% ----------------------------- Local functions -----------------------------

function ids = node_at(X, pts)
% Index of the mesh node at each point; stops if a point is not exactly a node.
    ids = zeros(size(pts, 1), 1);
    for i = 1:size(pts, 1)
        [d, ids(i)] = min(hypot(X(:, 1) - pts(i, 1), X(:, 2) - pts(i, 2)));
        if d > 1e-9, error('Point %d (%g,%g) is not a mesh node.', i, pts(i, 1), pts(i, 2)); end
    end
end

function [X, C] = renumber_first(X, C, pts)
% Renumber a mesh so that global nodes 1..n are the points pts (in order); the rest follow.
    nn = size(X, 1);
    first = node_at(X, pts);
    order = [first; setdiff((1:nn)', first)];
    newIdx = zeros(nn, 1);  newIdx(order) = (1:nn)';
    X = X(order, :);  C = newIdx(C);
end

function [X, C] = hand_mesh()
% 12 nodes: outer square corners and mid-edges plus a diamond hole. Nodes 1-4 = N1-N4.
    X = [-1 -1; 0 -1; 1 -1; 1 0; 1 1; 0 1; -1 1; -1 0;  0.2 0; 0 0.2; -0.2 0; 0 -0.2];
    C = [2 3 12; 3 9 12; 3 4 9; 4 5 9; 5 10 9; 5 6 10;
         6 7 10; 7 11 10; 7 8 11; 8 1 11; 1 12 11; 1 2 12];
    [X, C] = renumber_first(X, C, [0 1; 0 0.2; 0.2 0; 1 0]);
end

function [X, conn] = grid_mesh(hmax, p)
% Square grid plus three refined rings around the hole, Delaunay triangulation, hole removed.
% Even grid intervals and ring counts that are multiples of 4 put exact nodes at the report points.
    nx = 2*round(p.a/hmax);  ny = 2*round(p.b/hmax);
    [xg, yg] = meshgrid(linspace(-p.a, p.a, nx + 1), linspace(-p.b, p.b, ny + 1));
    P = [xg(:) yg(:)];
    P(hypot(P(:, 1), P(:, 2)) < p.R + 1.25*hmax, :) = [];
    radii = p.R + [0 0.5 1]*hmax;
    for j = 1:numel(radii)
        n = 4*ceil(max(12, ceil(2*pi*radii(j)/(hmax/2)))/4);
        t = linspace(0, 2*pi, n + 1)';  t(end) = [];
        c = cos(t);  s = sin(t);  c(abs(c) < 1e-12) = 0;  s(abs(s) < 1e-12) = 0;
        P = [P; radii(j)*c, radii(j)*s];
    end
    tri = delaunay(P(:, 1), P(:, 2));
    cen = (P(tri(:, 1), :) + P(tri(:, 2), :) + P(tri(:, 3), :))/3;
    tri(hypot(cen(:, 1), cen(:, 2)) < p.R, :) = [];
    used = unique(tri(:));  map = zeros(size(P, 1), 1);  map(used) = 1:numel(used);
    X = P(used, :);  conn = map(tri);
    [X, conn] = renumber_first(X, conn, p.pts);
end

function s = fem_solve(X, conn, p)
% Assemble, apply boundary conditions, solve and compute element and nodal flux for a triangle mesh.
    nn = size(X, 1);  ne = size(conn, 1);
    for e = 1:ne                                   % enforce counter-clockwise order
        [~, ~, twoA] = tri_geom(X(conn(e, :), :));
        if twoA < 0, conn(e, [2 3]) = conn(e, [3 2]); end
    end
    I = zeros(9*ne, 1);  J = I;  V = I;  cnt = 0;  Ae = zeros(ne, 1);
    for e = 1:ne
        nd = conn(e, :);  [Ke, Ae(e)] = element_K(X(nd, :), p.k, p.th);
        [ii, jj] = meshgrid(nd, nd);
        I(cnt+1:cnt+9) = ii(:);  J(cnt+1:cnt+9) = jj(:);  V(cnt+1:cnt+9) = Ke(:);  cnt = cnt + 9;
    end
    K = sparse(I, J, V, nn, nn);
    tol = 1e-8;
    left = find(abs(X(:, 1) + p.a) < tol);  right = find(abs(X(:, 1) - p.a) < tol);
    fixed = [left; right];  Tfix = [p.T2*ones(size(left)); p.T1*ones(size(right))];
    free = setdiff((1:nn)', fixed);                % insulated edges and hole: natural condition
    T = zeros(nn, 1);  T(fixed) = Tfix;
    T(free) = K(free, free) \ (-K(free, fixed)*Tfix);
    qe = zeros(ne, 2);
    for e = 1:ne
        nd = conn(e, :);  [bb, cc, twoA] = tri_geom(X(nd, :));
        qe(e, :) = -p.k*[bb*T(nd), cc*T(nd)]/twoA;
    end
    qn = zeros(nn, 2);  w = zeros(nn, 1);          % area-weighted nodal flux
    for e = 1:ne
        nd = conn(e, :);  qn(nd, :) = qn(nd, :) + Ae(e)*repmat(qe(e, :), 3, 1);  w(nd) = w(nd) + Ae(e);
    end
    qn = qn./w;
    s = struct('X', X, 'conn', conn, 'K', K, 'T', T, 'Q', full(K*T), 'qe', qe, 'qn', qn, ...
               'qmag', sqrt(sum(qn.^2, 2)), 'fixed', fixed, 'free', free);
end

function v = validate(s, p)
% Normalized FE temperature against the Rao series at all nodes.
    X = s.X;
    v.phiF = (s.T - p.T2)/(p.T1 - p.T2);
    err = v.phiF - (rao_ref(X(:, 1), X(:, 2), p.R, p.alpha) - p.T2)/(p.T1 - p.T2);
    v.rmse = sqrt(mean(err.^2));  v.emax = max(abs(err));
end

function T = rao_ref(x, y, R, al)
% Rao, Rao and Ariman (1971), Cartesian form, series through n = 4.
    r2 = x.^2 + y.^2;
    P = {x, x.^2 - y.^2, x.^3 - 3*x.*y.^2, x.^4 - 6*x.^2.*y.^2 + y.^4};
    T = al(1)/2*ones(size(x));
    for n = 1:4, T = T + al(n+1)*P{n}.*(1 + (R^2./r2).^n); end
end

function m = rao_flux(x, y, p)
% Heat flux magnitude of the Rao series from a central difference of its temperature.
    e = 1e-6;
    gx = (rao_ref(x + e, y, p.R, p.alpha) - rao_ref(x - e, y, p.R, p.alpha))/(2*e);
    gy = (rao_ref(x, y + e, p.R, p.alpha) - rao_ref(x, y - e, p.R, p.alpha))/(2*e);
    m = p.k*hypot(gx, gy);
end

function [bb, cc, twoA] = tri_geom(xy)
    x = xy(:, 1);  y = xy(:, 2);
    bb = [y(2) - y(3), y(3) - y(1), y(1) - y(2)];
    cc = [x(3) - x(2), x(1) - x(3), x(2) - x(1)];
    twoA = (x(2) - x(1))*(y(3) - y(1)) - (x(3) - x(1))*(y(2) - y(1));
end

function [Ke, A] = element_K(xy, k, th)
    [bb, cc, twoA] = tri_geom(xy);  A = twoA/2;
    Ke = k*th/(4*A)*(bb'*bb + cc'*cc);
end

function [minAng, minQ, meanQ] = mesh_quality(X, conn)
% Smallest interior angle (deg) and element quality q = 4*sqrt(3)*area/(l1^2 + l2^2 + l3^2); q = 1 is equilateral.
    P1 = X(conn(:, 1), :);  P2 = X(conn(:, 2), :);  P3 = X(conn(:, 3), :);
    l1 = hypot(P2(:, 1) - P3(:, 1), P2(:, 2) - P3(:, 2));
    l2 = hypot(P3(:, 1) - P1(:, 1), P3(:, 2) - P1(:, 2));
    l3 = hypot(P1(:, 1) - P2(:, 1), P1(:, 2) - P2(:, 2));
    A  = 0.5*abs((P2(:, 1) - P1(:, 1)).*(P3(:, 2) - P1(:, 2)) - (P3(:, 1) - P1(:, 1)).*(P2(:, 2) - P1(:, 2)));
    a1 = acosd((l2.^2 + l3.^2 - l1.^2)./(2*l2.*l3));
    a2 = acosd((l3.^2 + l1.^2 - l2.^2)./(2*l3.*l1));
    a3 = acosd((l1.^2 + l2.^2 - l3.^2)./(2*l1.*l2));
    minAng = min([a1; a2; a3]);
    q = 4*sqrt(3)*A./(l1.^2 + l2.^2 + l3.^2);
    minQ = min(q);  meanQ = mean(q);
end

function [pObs, fExt, gci] = richardson(f)
% f = [coarse; medium; fine] with a refinement ratio of 2; Roache's grid convergence index, Fs = 1.25.
    pObs = log2(abs((f(2) - f(1))/(f(3) - f(2))));
    fExt = f(3) + (f(3) - f(2))/(2^pObs - 1);
    gci = 100*1.25*abs((f(3) - f(2))/f(3))/(2^pObs - 1);
end

function label_nodes(X, ids, off)
% Red node numbers next to the nodes.
    for i = ids
        text(X(i, 1) + off, X(i, 2) + off, num2str(i), 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 11);
    end
end

function save_figure(fig, file)
% Hide the axes toolbars so they do not appear in the exported image.
    for ax = findall(fig, 'Type', 'axes')'
        try, ax.Toolbar.Visible = 'off'; catch, end
    end
    exportgraphics(fig, file, 'Resolution', 160);
    fprintf('Saved %s\n', file);
end
