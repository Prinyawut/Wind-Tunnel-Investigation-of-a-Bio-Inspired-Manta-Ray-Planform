% Manta Ray Wind Tunnel Lab
% AEROLAB wind tunnel, The Citadel, 12/2/2026
% Data files: test3 = angle sweep at 50 mph, test5 = speed sweep, test6 = sting only

clear; clc; close all;

%% constants
S = 0.1832;        % reference area (ft^2)
c = 0.0993;        % mean aerodynamic chord (m)
AR = 2.35;         % aspect ratio
nu = 1.526e-5;     % kinematic viscosity of air at 72 F (m^2/s)

%% load data
% readmatrix turns the text columns (timestamp, 'Normal') into NaN, so keep columns 2-7
% columns after that: 1=q(psf) 2=V(mph) 3=alpha(deg) 4=N(lbf) 5=A(lbf) 6=M(in-lbf)
set1  = readmatrix('Khamchai_test3.txt', 'FileType', 'text', 'Delimiter', '\t', 'NumHeaderLines', 9);
set2  = readmatrix('Khamchai_test5.txt', 'FileType', 'text', 'Delimiter', '\t', 'NumHeaderLines', 9);
sting = readmatrix('Khamchai_test6.txt', 'FileType', 'text', 'Delimiter', '\t', 'NumHeaderLines', 9);
set1  = set1(:, 2:7);   set1  = set1(~isnan(set1(:,1)), :);
set2  = set2(:, 2:7);   set2  = set2(~isnan(set2(:,1)), :);
sting = sting(:, 2:7);  sting = sting(~isnan(sting(:,1)), :);

%% wind-off data (model weight at each angle)
off = set1(set1(:,1) < 0.01, :);
alpha_off = off(:,3);
N_off = off(:,4);
A_off = off(:,5);

%% sting tare
% sting only was run at 5 speeds at 0, 6, 12 deg
% slope of force vs q = aero force on the sting per psf
tare_angles = [0 6 12];
N_slope = zeros(1,3);
A_slope = zeros(1,3);
for i = 1:3
    rows = abs(sting(:,3) - tare_angles(i)) < 1;
    pN = polyfit(sting(rows,1), sting(rows,4), 1);
    pA = polyfit(sting(rows,1), sting(rows,5), 1);
    N_slope(i) = pN(1);
    A_slope(i) = pA(1);
end

%% SET 1: angle sweep at 50 mph
on = set1(set1(:,1) > 0.5, :);
q = on(:,1);
alpha = on(:,3);

% sting tare was only measured up to 12 deg, so use the 12 deg value above that
a_tare = min(alpha, 12);
N = on(:,4) - interp1(alpha_off, N_off, alpha) - interp1(tare_angles, N_slope, a_tare) .* q;
A = on(:,5) - interp1(alpha_off, A_off, alpha) - interp1(tare_angles, A_slope, a_tare) .* q;

CN = N ./ (q*S);
CA = A ./ (q*S);
CL = CN.*cosd(alpha) - CA.*sind(alpha);
CD = CN.*sind(alpha) + CA.*cosd(alpha);

% average the 3 repeats at each angle
angles = 0:2:20;
CL_avg = zeros(size(angles)); CL_std = zeros(size(angles));
CD_avg = zeros(size(angles)); CD_std = zeros(size(angles));
a_avg  = zeros(size(angles));
for i = 1:length(angles)
    k = abs(alpha - angles(i)) < 1;
    a_avg(i)  = mean(alpha(k));
    CL_avg(i) = mean(CL(k));  CL_std(i) = std(CL(k));
    CD_avg(i) = mean(CD(k));  CD_std(i) = std(CD(k));
end
LD_avg = CL_avg ./ CD_avg;

% print table
disp('alpha     CL      CD      L/D')
disp([a_avg' CL_avg' CD_avg' LD_avg'])

%% results
p = polyfit(a_avg(1:6), CL_avg(1:6), 1);        % linear part 0-10 deg
CLa_theory = 2*pi*AR/(2 + sqrt(AR^2 + 4)) * pi/180;
[CLmax, i1] = max(CL_avg);
[LDmax, i2] = max(LD_avg);
pp = polyfit(CL_avg(1:7).^2, CD_avg(1:7), 1);   % drag polar 0-12 deg
e = 1/(pi*AR*pp(1));
Re = mean(on(:,2))*0.44704*c/nu;

fprintf('\nRe = %.0f\n', Re)
fprintf('lift slope = %.4f per deg (theory = %.4f)\n', p(1), CLa_theory)
fprintf('CL at 0 deg = %.3f\n', CL_avg(1))
fprintf('CLmax = %.3f at %.1f deg\n', CLmax, a_avg(i1))
fprintf('L/Dmax = %.2f at %.1f deg\n', LDmax, a_avg(i2))
fprintf('drag polar: CD = %.4f + %.4f CL^2, e = %.2f\n', pp(2), pp(1), e)

%% SET 2: speed sweep at 0, 6, 12 deg
speeds = [30 40 50 60 70];
CL_speed = zeros(3,5);
Re_speed = zeros(3,5);
for i = 1:3
    for j = 1:5
        if speeds(j) == 50
            data = on;          % 50 mph points come from set 1
        else
            data = set2;
        end
        k = abs(data(:,3) - tare_angles(i)) < 1 & abs(data(:,2) - speeds(j)) < 5;
        qq = data(k,1);
        aa = data(k,3);
        Nk = data(k,4) - interp1(alpha_off, N_off, aa) - N_slope(i)*qq;
        Ak = data(k,5) - interp1(alpha_off, A_off, aa) - A_slope(i)*qq;
        CLk = (Nk./(qq*S)).*cosd(aa) - (Ak./(qq*S)).*sind(aa);
        CL_speed(i,j) = mean(CLk);
        Re_speed(i,j) = mean(data(k,2))*0.44704*c/nu;
    end
end
disp(' ')
disp('CL vs speed (rows = 0, 6, 12 deg; columns = 30-70 mph)')
disp(CL_speed)

%% plots
figure
plot(a_avg, CL_avg, 'bo-', 'LineWidth', 2, 'MarkerFaceColor', 'b')
hold on
x = -1:21;
plot(x, CLa_theory*(x + p(2)/p(1)), 'k--', 'LineWidth', 1.5)
xlabel('Angle of attack (deg)')
ylabel('C_L')
title('Lift Coefficient vs Angle of Attack')
legend('Measured', 'Helmbold theory', 'Location', 'southeast')
grid on
saveas(gcf, 'CL_vs_alpha.png')

figure
plot(a_avg, LD_avg, 'bo-', 'LineWidth', 2, 'MarkerFaceColor', 'b')
xlabel('Angle of attack (deg)')
ylabel('L/D')
title('Lift-to-Drag Ratio vs Angle of Attack')
grid on
saveas(gcf, 'LD_vs_alpha.png')

figure
plot(CL_avg.^2, CD_avg, 'bo', 'MarkerFaceColor', 'b')
hold on
x2 = 0:0.05:1.5;
plot(x2, polyval(pp, x2), 'k--', 'LineWidth', 1.5)
xlabel('C_L^2')
ylabel('C_D')
title('Drag Polar')
legend('Measured', 'Linear fit (0-12 deg)', 'Location', 'northwest')
grid on
saveas(gcf, 'drag_polar.png')

figure
plot(Re_speed(1,:), CL_speed(1,:), 'bo-', 'LineWidth', 2, 'MarkerFaceColor', 'b')
hold on
plot(Re_speed(2,:), CL_speed(2,:), 'rs-', 'LineWidth', 2, 'MarkerFaceColor', 'r')
plot(Re_speed(3,:), CL_speed(3,:), 'g^-', 'LineWidth', 2, 'MarkerFaceColor', 'g')
xlabel('Reynolds number')
ylabel('C_L')
title('Lift Coefficient vs Reynolds Number')
legend('0 deg', '6 deg', '12 deg', 'Location', 'northeast')
ylim([0 1.4])
grid on
saveas(gcf, 'CL_vs_Re.png')
