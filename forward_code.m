clearvars; close all; clc;
tic

%% Load TL parameters
data    = xlsread('Kendrapara_allprams');
kparams = data(:,2:end);

%% ===== Orbit and temperature calculation =====
e = 0.44;
a = 1.88;

T_orbit_days = sqrt(a^3)*365.25;   % orbital period (days)
dt_days      = 0.25;               % time step (days)
t_orbit      = 0:dt_days:T_orbit_days;

% Arrays to store results
r_values = zeros(size(t_orbit));   % Distance from Sun

% Solve Kepler's equation and compute distance
parfor i = 1:length(t_orbit)
    t = t_orbit(i);
    M = 2*pi*t/T_orbit_days;       % Mean anomaly

    % Initial guess for eccentric anomaly
    E = M + e*sin(M)/(1 - sin(M + e) + sin(M));

    % Newton-Raphson iteration
    tol      = 1e-12;
    max_iter = 50;
    count    = 0;
    corrn    = 1;

    while abs(corrn) > tol && count < max_iter
        F     = E - e*sin(E) - M;
        dF    = 1.0 - e*cos(E);
        corrn = F/dF;
        E     = E - corrn;
        count = count + 1;
    end

    % Distance from Sun
    r_values(i) = a*(1 - e*cos(E));
end

%% Constants for temperature calculation
absorptivity    = 0.65;
E_emissivity = 0.85;
b_stefan     = 5.670374419e-8;
H_solar      = 1361;

% Orbit temperature in Kelvin
T_orbit_K = ((absorptivity* 0.25 * H_solar) ./ ...
            (E_emissivity * b_stefan * r_values.^2)).^(1/4);

% Time for one orbit in years
t_orbit_years   = t_orbit ./ 365.25;
t_orbit_yr_last = t_orbit_years(end);

%% ===== Quarter-year sampled repeated temperature series =====
t_cycle = [0; 0.25; 0.5; 0.75] * t_orbit_yr_last;
T_cycle = interp1(t_orbit_years, T_orbit_K, t_cycle, 'linear', 'extrap');

% Repeat until tmax
tmax_years = 0.5e6;
Nrepeat    = ceil(tmax_years / t_orbit_yr_last);

t_rep = repmat(t_cycle(:), Nrepeat, 1) + ...
        kron((0:Nrepeat-1)'*t_orbit_yr_last, ones(length(t_cycle),1));
T_rep = repmat(T_cycle(:), Nrepeat, 1);

% Convert time to Myr
time_Myr = t_rep ./ 1e6;

% Final matrix
tT_final = [time_Myr, T_rep];

timeM = tT_final(:,1);
tempM = tT_final(:,2);

%% ===== Figure 4: Orbit Temperature Evolution =====
f4 = figure(4);
set(gcf,'Color','w')

time_yr = timeM * 1e6;

plot(time_yr, tempM, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 4, ...
    'MarkerFaceColor', [0.2 0.4 0.8], ...
    'Color', [ 0.4940    0.1840    0.5560]);

hold on
axis square
box on

xlim([0 10])
xticks(0:2:10)
ylim([100 300])
yticks(100:50:300)

xlabel('Time (years)', 'FontSize', 20)
ylabel('Temperature (K)', 'FontSize', 20)

set(gca, 'FontSize', 20, 'LineWidth', 1.2)

%% Find perihelion and aphelion
[Tmax, idx_max] = max(tempM);
[Tmin, idx_min] = min(tempM);

% Perihelion
scatter(time_yr(idx_max), Tmax, 120, 'r', 'filled')
text(time_yr(idx_max), Tmax+5, 'Perihelion', ...
    'Color', 'r', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Arial')

% Aphelion
scatter(time_yr(idx_min), Tmin, 120, 'k', 'filled')
text(time_yr(idx_min), Tmin-8, 'Aphelion', ...
    'Color', 'k', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Arial')

%% ===== Calculate n/N =====
nN = zeros(length(timeM), size(kparams,1));
for k = 1:size(kparams,1)
    nN(:,k) = TLModel_GOK(timeM, tempM, kparams(k,:));
end

%% ===== Figure 2: n-bar evolution =====
%% ===== Figure 2: n-bar evolution =====
f2 = figure(2);
set(gcf,'Color','w')
axis square
box on
hold on

h1 = plot(timeM, nN(:,1), 'LineWidth', 2.0);
h2 = plot(timeM, nN(:,2), 'LineWidth', 2.0);
h3 = plot(timeM, nN(:,3), 'LineWidth', 2.0);


xlim([0 tmax_years/1e6])
ylim([0 1])
yticks(0:0.2:1)

xlabel('Time (Myr)', 'FontSize', 20)
ylabel('n̄', 'Interpreter', 'tex', 'FontSize', 20)

lgd2 = legend([h1 h2 h3], ...
    {'TL trap of 250 to 260 \circC', ...
     'TL trap of 260 to 270 \circC', ...
     'TL trap of 270 to 280 \circC'}, ...
    'Location', 'southeast');
set(lgd2, 'FontSize', 12)

set(gca, 'FontSize', 20, 'LineWidth', 1.2)

%% ===== Figure 3: Meteoroid Orbit =====
b       = a*sqrt(1-e^2);
Nframes = 500;
theta   = linspace(0, 2*pi, Nframes);

% Ellipse centered at origin first
x0 = a*cos(theta);
y0 = b*sin(theta);

% Shift ellipse so Sun is at one focus
x_shift = -a*e;
x = x0 + x_shift;
y = y0;

% Sun coordinates
x_sun = 0;
y_sun = 0;

f3 = figure(3);
clf
set(gcf,'Color','w')

hold on
xlim([-4 2]);
ylim([-3 3]);
xticks(-4:1:2);
yticks(-3:1:3);
axis square
box on

% Orbit
hOrbit = plot(x, y, 'Color', [0.4940    0.1840    0.5560], 'LineWidth', 1.2);

% Sun glow effect
scatter(x_sun, y_sun, 1400, [1 0.9 0.2], 'filled', ...
    'MarkerFaceAlpha', 0.25, 'HandleVisibility', 'off');
scatter(x_sun, y_sun, 600, [1 0.8 0], 'filled', ...
    'MarkerFaceAlpha', 0.7, 'HandleVisibility', 'off');

% Sun core
hSun = scatter(x_sun, y_sun, 250, [1 0.5 0], 'filled');

% Meteoroid
hMeteor = scatter(x(91), y(91), 130, [0.4940    0.1840    0.5560], ...
    'filled', 'MarkerEdgeColor', 'k');

% Orbit direction arrow
quiver(x(200), y(200), ...
       x(210)-x(200), y(210)-y(200), ...
       0, 'Color', [0.4940    0.1840    0.5560], ...
       'LineWidth', 1.0, 'MaxHeadSize', 2, ...
       'HandleVisibility', 'off');

% Keep orbit centered in the figure
x_center   = mean([min(x) max(x)]);
y_center   = mean([min(y) max(y)]);
x_half     = (max(x) - min(x))/2;
y_half     = (max(y) - min(y))/2;
pad        = 0.5;
half_range = max([x_half y_half]) + pad;

% xlim([x_center-half_range, x_center+half_range])
% % xticks(x_center-half_range:1:x_center+half_range)
% ylim([y_center-half_range, y_center+half_range])
% yticks(y_center-half_range:1:y_center+half_range)

xlabel('Distance (AU)', 'FontSize', 20)
ylabel('Distance (AU)', 'FontSize', 20)

% Legend inside axes
lgd = legend([hOrbit hSun hMeteor], ...
    {'Orbit', 'Sun', 'Meteoroid'}, ...
    'Location', 'northeast');
set(lgd, 'Box', 'on', 'FontSize', 15, 'FontName', 'Arial')

set(gca, 'FontSize', 20, 'LineWidth', 1.2)

toc