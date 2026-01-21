clear 
close all
clc

%% Initial Condition PLANETARY Mission
% Mission Datas
a = 18886; % km % Semi-major axis
e =  0.5797; % Eccentricity
i = deg2rad(64.2816) ;  %rad % Inclination
OM = deg2rad(150) ;  %rad % 150 Right Ascension of the Ascending Node
om = deg2rad(50) ;        %rad Argument of Perigee
th_0 = deg2rad(25) ;     %rad  True Anomaly
Re = astroConstants(23); %[km]
J2 = 0.00108263;
cR = 1.0; 
AM = 5; %[m^2/kg]

% General Information
mu = astroConstants(13); %gravitational parameter [km^3/s^2]
[r0 , v0] = kep2car(a,e,i,OM,om,th_0,mu);
y0 = [r0 , v0];

%% Generate Orbit with the Two-Body Problem
% Time useful for considerations throughout the code
Tper = 2*pi*sqrt( a^3/mu ); % Orbital period [s]
T_10 = 10*Tper; % Period of 10 orbits [s]
T_10d = 10*(23*3600+56*60+4); % 10 days [s]
time = [Tper , T_10 , T_10d];

% Choose the desired time end for the ground track;
% time(1) = single orbit; time(2) = 10 orbits; time(3) = 20 days;
end_time = time(3);

% Time vector used for the propagation of the orbits
tspan = linspace(0,100*Tper,1e4);

% Options for tolerances in intergation
options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14 );
%% Plot for nominal orbit
[T_nom, Y_nom] = ode113(@(t,y) ode_2bp(t,y,mu), 0:Tper, y0, options);

figure('Name' ,'Nominal orbit')
title('Two-body problem orbit');
plot_sphere((0), (0), (0), astroConstants(23), 'Earth', 'earth.jpg')
hold on
plot3( Y_nom(:,1), Y_nom(:,2), Y_nom(:,3), '-' ,LineWidth=2);
xlabel('X [km]'); ylabel('Y [km]'); zlabel('Z [km]');
axis equal;
grid on;

%% GROUND TRACK FOR NOMINAL ORBITS
% Ground Track of different number of non perturbed orbits;
greenwich0 = deg2rad(15); 
n_orb = floor(end_time/Tper);
name = 'Nominal Orbit';
groundTrack_analysis(y0 , end_time , n_orb, 0 , name,AM)

% Repeating Ground Track of different number of non perturbed orbits with
% modified semi-major axis

k= 10;  %satellite revolutions
m= 3;   %Earth revolutions

a_mod = repeating_groundtrack(k, m) % Modified semi_major axis
[r0_mod,v0_mod] = kep2car(a_mod,e,i,OM,om,th_0,mu);
y0_mod = [r0_mod, v0_mod];

name = 'Modified semi major axis Nominal Orbit';
groundTrack_analysis(y0_mod , end_time , n_orb, 0 , name,AM);

%% GROUND TRACK FOR PERTUBED ORBITS
% Nominal orbit ground track with J2 & SRP disturbances
name = 'Perturbed Orbit';
groundTrack_analysis(y0 , end_time , n_orb, 1 , name,AM)

% Modified semi-major axis orbit ground track with J2 & SRP disturbances
name = 'Modified semi major axis Perturbed Orbit';
groundTrack_analysis(y0_mod , end_time , n_orb, 1 , name,AM)

%% GAUSS RAPRESENTATION
% Propagation of the orbits using Gauss method
n_orb = floor(tspan(end)/Tper);
yG = [a,e, i, OM, om, th_0]; % Initial orbital parameters
[T_gauss, kep_elements] = ode113(@(t,y) eq_motion(t,y, mu, 'gauss',AM), tspan, yG, options);

kep_elements(:, 3) = unwrap(kep_elements(:, 3));
kep_elements(:, 4) = unwrap(kep_elements(:, 4));
kep_elements(:, 5) = unwrap(kep_elements(:, 5));
kep_elements(:, 6) = unwrap(kep_elements(:, 6));

Y_gauss = zeros(length(T_gauss),6);

for z = 1:length(T_gauss)
    [rr, vv] = kep2car(kep_elements(z, 1), kep_elements(z, 2), kep_elements(z, 3), kep_elements(z, 4), kep_elements(z, 5), kep_elements(z, 6),  mu);
    Y_gauss(z, 1:3)=rr;
    Y_gauss(z, 4:6)=vv;
end

% Plot of the Gauss propagation orbit
figure('Name','Gauss Orbit Propagation','NumberTitle','off')
title('Gauss orbit propagation');
plot_sphere((0), (0), (0), astroConstants(23), 'Earth', 'earth.jpg')
hold on
color = linspace(0,n_orb,length(T_gauss));
scatter3(Y_gauss(:,1), Y_gauss(:,2), Y_gauss(:,3), 3, color, 'filled');
colormap(jet);
colorbar;
xlabel('X [km]'); ylabel('Y [km]'); zlabel('Z [km]');
axis equal;
grid on;

%% Evolution of each orbital element wrt the number of orbits
t_elem_ev = tspan./Tper; % Number of orbits;
figure('Name','Evolution of Keplerian elements with Gauss propagation','NumberTitle','off');
subplot(2,3,1)
plot(t_elem_ev, kep_elements(:,1));
xlabel('Number of orbits');
ylabel('Semi-major Axis [km]');
title('Evolution of Semi-Major Axis (a)');
grid on

subplot(2,3,2);
plot(t_elem_ev, kep_elements(:,2));
xlabel('Number of orbits');
ylabel('Eccentricity');
title('Evolution of eccentricity (e)');
grid on

subplot(2,3,3);
plot(t_elem_ev, rad2deg(kep_elements(:,3)));
xlabel('Number of orbits');
ylabel('Inclination [degree]');
title('Evolution of inclination (i)');
grid on

subplot(2,3,4);
plot(t_elem_ev, rad2deg(kep_elements(:,4)));
xlabel('Number of orbits');
ylabel('Right Ascension [degree]');
title('Evolution of RA (OM)');
grid on

subplot(2,3,5);
plot(t_elem_ev, rad2deg(kep_elements(:,5)));
xlabel('Number of orbits');
ylabel(' Anomaly of the perigee [degree]');
title('Evolution of Perigee Anomaly (om)');
grid on

subplot(2,3,6);
plot(t_elem_ev, rad2deg(kep_elements(:, 6)));
xlabel('Number of orbits');
ylabel('True Anomaly [degree]');
title('Evolution of True Anomaly (th)');
grid on

%% CARTESIAN RAPRESENTATION
% Inizializing all orbital elements for Cartesian Propagation
a_car = zeros(length(tspan) , 1);
e_car = zeros(length(tspan) , 1);
i_car = zeros(length(tspan) , 1);
Om_car = zeros(length(tspan) , 1);
om_car = zeros(length(tspan) , 1);
th_car = zeros(length(tspan) , 1);

% Cartesian propagation
[T_per, Y_per] = ode113(@(t,y) eq_motion(t,y, mu, 'cart',AM), tspan, y0, options );

for l = 1: length(tspan)
    rr = Y_per(l, 1:3);
    vv = Y_per(l, 4:6);
    [a_car(l),e_vect,e_car(l),i_car(l),Om_car(l),om_car(l),th_car(l)] = car2kep(rr,vv,mu);  
end 

%% Relative error
% Unwrap is requested in order to avoid singularities;
i_car = unwrap(deg2rad(i_car)); % [rad]
Om_car = unwrap(deg2rad(Om_car)); % [rad]
om_car = unwrap(deg2rad(om_car)); % [rad]
th_car = unwrap(deg2rad(th_car)); % [rad]

a_gauss= kep_elements(:,1);
e_gauss = kep_elements(:,2);
i_gauss = rad2deg(kep_elements(:,3)); % [deg]
Omega_gauss= rad2deg(kep_elements(:,4)); % [deg]
omega_gauss = rad2deg(kep_elements(:,5)); % [deg]
th_gauss = rad2deg(kep_elements(:, 6)); % [deg]

i_car = rad2deg(i_car); % [deg]
Om_car = rad2deg(Om_car); % [deg]
om_car = rad2deg(om_car); % [deg]
th_car = rad2deg(th_car); % [deg]

% Computation of the relative errors between all the orbital elements in
% the two different propagation methods
rel_error_a = abs(a_car -a_gauss) ./ a;
rel_error_e = abs((e_car - e_gauss));
rel_error_i = abs((i_car - i_gauss) ./ (360));
rel_error_Omega = abs(( Om_car - Omega_gauss) ./ (360));
rel_error_omega = abs((om_car - omega_gauss) ./ (360));
rel_error_th = abs(( th_car - th_gauss) ./ th_gauss);

% Computation of the infinite norm of the relative errors
err_a = norm(rel_error_a,inf);
err_e = norm(rel_error_e,inf);
err_i = norm(rel_error_i,inf);
err_Omega = norm(rel_error_Omega,inf);
err_omega = norm(rel_error_omega,inf);
err_th = norm(rel_error_th,inf);

%% Plot of the relative errors
figure;
semilogy(t_elem_ev, rel_error_a, 'LineWidth', 2);
hold on;
semilogy(t_elem_ev, rel_error_e, 'LineWidth', 2);
semilogy(t_elem_ev, rel_error_i, 'LineWidth', 2);
semilogy(t_elem_ev, rel_error_Omega, 'LineWidth', 2);
semilogy(t_elem_ev, rel_error_omega, 'LineWidth', 2);
semilogy(t_elem_ev, rel_error_th, 'LineWidth', 2);
hold off;
title('Relative Errors in Orbital Elements');
legend('Semi-Major Axis', 'Eccentricity', 'Inclination', 'Right Ascension of Ascending Node', 'Argument of Perigee', 'True Anomaly');
xlabel('Number of orbits');
ylabel('Relative Error');

subplot(2, 3, 1);
plot(t_elem_ev, a_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, a_car, 'LineWidth', 2);
hold off;
title('Comparison of Semi-Major Axis: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('Semi-Major Axis [km]');

subplot(2, 3, 2);
plot(t_elem_ev, e_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, e_car, 'LineWidth', 2);
hold off;
title('Comparison of Eccentricity: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('Eccentricity');

subplot(2, 3, 3);
plot(t_elem_ev, i_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, i_car, 'LineWidth', 2);
hold off;
title('Comparison of Inclination: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('Inclination');

subplot(2, 3, 4);
plot(t_elem_ev, Omega_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, Om_car, 'LineWidth', 2);
hold off;
title('Comparison of Omega: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('Omega');

subplot(2, 3, 5);
plot(t_elem_ev, omega_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, om_car, 'LineWidth', 2);
hold off;
title('Comparison of omega: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('omega');

subplot(2, 3, 6);
plot(t_elem_ev, th_gauss, 'LineWidth', 2);
hold on;
plot(t_elem_ev, th_car, 'LineWidth', 2);
hold off;
title('Comparison of True Anomaly: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Location','best');
xlabel('Number of orbits');
ylabel('True Anomaly');


figure('Name','Evolution of Keplerian elements relative error between Cartesian and Gauss propagation','NumberTitle','off')
subplot(2,3,1)
semilogy(t_elem_ev, rel_error_a, 'LineWidth', 1)
title('semi major axis')

subplot(2,3,2)
semilogy(t_elem_ev, rel_error_e, 'LineWidth', 1)
title('eccentricity')

subplot(2,3,3)
semilogy(t_elem_ev, rel_error_i, 'LineWidth', 1)
title('inclination')

subplot(2,3,4)
semilogy(t_elem_ev, rel_error_Omega, 'LineWidth', 1)
title('Omega')

subplot(2,3,5)
semilogy(t_elem_ev, rel_error_omega, 'LineWidth', 1)
title('omega')

subplot(2,3,6)
semilogy(t_elem_ev, rel_error_th, 'LineWidth', 1)
title('true anomaly')


%% FILTERING
T_y = 362.25*T_10d/10; % Seconds in an year
kep_elements_secular = movmean(kep_elements,8*Tper); % 
kep_elements_long = movmean(kep_elements,Tper);

% Setting useful time scale to recognize secular evolution
t_sec = tspan/T_y; % Time in years

subplot(2, 3, 1);
plot(t_sec, a_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, a_car, 'LineWidth', 2);
plot(t_sec, kep_elements_secular(:,1), 'LineWidth', 2)
plot(t_sec, kep_elements_long(:,1), 'LineWidth', 2)
title('Comparison of Semi-Major Axis: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('Semi-Major Axis [km]');

subplot(2, 3, 2);
plot(t_sec, e_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, e_car, 'LineWidth', 2);
plot(t_sec, kep_elements_secular(:,2), 'LineWidth', 2)
plot(t_sec, kep_elements_long(:,2), 'LineWidth', 2)
title('Comparison of Eccentricity: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('Eccentricity [-]');

subplot(2, 3, 3);
plot(t_sec, i_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, i_car, 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_secular(:,3)), 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_long(:,3)), 'LineWidth', 2);
title('Comparison of Inclination: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('Inclination');

subplot(2, 3, 4);
plot(t_sec, Omega_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, Om_car, 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_secular(:,4)), 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_long(:,4)), 'LineWidth', 2);
title('Comparison of Omega: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('Omega');

subplot(2, 3, 5);
plot(t_sec, omega_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, om_car, 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_secular(:,5)), 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_long(:,5)), 'LineWidth', 2);
title('Comparison of omega: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('omega');

subplot(2, 3, 6);
plot(t_sec, th_gauss, 'LineWidth', 2);
hold on;
plot(t_sec, th_car, 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_secular(:,6)), 'LineWidth', 2);
plot(t_sec, rad2deg(kep_elements_long(:,6)), 'LineWidth', 2);
title('Comparison of True Anomaly: Gauss vs. Cartesian');
legend('Gauss Propagation', 'Cartesian Propagation','Long term filtered','Short term filtered','location','best');
xlabel('Time [years]');
ylabel('True Anomaly');


%% COMPARISON WITH A REAL S/C 
clear
% Times vector defined as times(1) number 20 minutes intervals in a day (discretization interval of the selected TLEs);
% times(2) number of days to take into account;

AM_real = 0.031; %[m^2/kg]
times = [24*3, 2] ;
[Real_Datas] = comp_RealData_Sat('molniya_1_88.txt',times,31,3,AM_real);
