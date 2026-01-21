function [Real_Datas] = comp_RealData_Sat(NameFile,time_data,HeaderLines,iPlanet,AM)
%           Comparizing between real data and the our solution evaluated by
%           Gauss method
%           Inputs: 
%[1x1]          NameFile : string of the ephemeris file
%[1x2]          time_data : set of time data 
%               - time_data(1) : span of time [s/min/h]
%               - time_data(2) : days taken in consideration             
%[1x1]          HeaderLines : Start of the file datas 
%[1x1]          iPlanet1 : Integer number identifying the celestial body (< 11)
%                   1:   Mercury
%                   2:   Venus
%                   3:   Earth
%                   4:   Mars
%                   5:   Jupiter
%                   6:   Saturn
%                   7:   Uranus
%                   8:   Neptune
%                   9:   Pluto
%                   10:  Sun
%[1x1]              AM: effective satellite projected area to total satellite
%               mass ratio [m^2/kg]
%
%           Outputs:
%[Nx6]          Real_Datas = Data set of ephemeris :
%               - Real_Datas(N,1) =  a : semi-major axis [km]
%               - Real_Datas(N,2) =  e : norm of eccentricity
%               - Real_Datas(N,3) =  i : inclination angle [deg]
%               - Real_Datas(N,4) =  RAAN : Right Ascension of Ascending Node [deg]
%               - Real_Datas(N,5) =  ArgP : Argument of Pericentre [deg]
%               - Real_Datas(N,6) =  Theta : True Anomaly [deg]
%           Contributor:
%               Alessandro Castelanelli Oddo & Paolo Castoldi
%           Version:
%               03/1/24 : First Version

mu = astroConstants(iPlanet + 10);
[Real_Datas] = ephemeris2kep(NameFile,time_data(1)*time_data(2),HeaderLines);
% semi-major axis [km] , eccentricity [-] , inclination [rad] , RAAN [rad] , argument of pericentre [rad] , true anomaly [rad]
kep0 = Real_Datas(1,:);
kep0(3) = deg2rad(kep0(3));
kep0(4) = deg2rad(kep0(4));
kep0(5) = deg2rad(kep0(5));
kep0(6) = deg2rad(kep0(6));


T_SC = time_data(2)*time_data(1);
tspan1 = 0:1200*T_SC;
tspan = 0:T_SC;
options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14 ); 
[~, int_sol_1] = ode113(@(t,y) eq_motion(t,y, mu,'gauss',AM), tspan1, kep0, options);
int_sol = zeros(length(tspan),6);
for k = 0 : T_SC
    for l = 1 : 6
        int_sol(k+1,l) = int_sol_1(find(tspan1 == 1200*k),l);
    end
end

% Plotting
int_sol(:,3) = rad2deg(int_sol(:,3));
int_sol(:,4) = rad2deg(int_sol(:,4));
int_sol(:,5) = rad2deg(int_sol(:,5));
int_sol(:,6) = rad2deg(int_sol(:,6));

% Elements Evaluated
    a_eval = int_sol(:,1);
    e_eval = int_sol(:,2);
    i_eval = int_sol(:,3);
    Omega_eval = int_sol(:,4);
    omega_eval = int_sol(:,5);
    Theta_eval = int_sol(:,6);


% Elements From Datas
a_data = Real_Datas(:,1);
e_data = Real_Datas(:,2);
i_data = Real_Datas(:,3);
Omega_data = Real_Datas(:,4);
omega_data = Real_Datas(:,5);
Theta_data = rad2deg(unwrap(deg2rad(Real_Datas(:,6))));

rel_error_a = abs(a_eval - a_data) ./ a_data;
rel_error_e = abs((e_eval - e_data));
rel_error_i = abs((i_eval - i_data) ./ (360));
rel_error_Omega = abs(( Omega_eval - Omega_data) ./ (360));
rel_error_omega = abs((omega_eval - omega_data) ./ (360));
rel_error_th = abs(( Theta_eval - Theta_data) ./ 360);

% Convert tspan in a more suitable time scale
tspan_y = tspan./(365.25*86400); % Time vector expressed in years

% Plot of the relative errors
figure;
semilogy(tspan_y, rel_error_a, 'LineWidth', 2);
hold on;
semilogy(tspan_y, rel_error_e, 'LineWidth', 2);
semilogy(tspan_y, rel_error_i, 'LineWidth', 2);
semilogy(tspan_y, rel_error_Omega, 'LineWidth', 2);
semilogy(tspan_y, rel_error_omega, 'LineWidth', 2);
semilogy(tspan_y, rel_error_th, 'LineWidth', 2);
hold off;
title('Relative Errors in Orbital Elements');
legend('Semi-Major Axis', 'Eccentricity', 'Inclination', 'Right Ascension of Ascending Node', 'Argument of Perigee', 'True Anomaly');
xlabel('Time [years]');
ylabel('Relative Error');

subplot(2, 3, 1);
plot(tspan_y, a_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, a_data, 'LineWidth', 2);
hold off;
title('Comparison of Semi-Major Axis: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('Semi-Major Axis (km)');

subplot(2, 3, 2);
plot(tspan_y, e_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, e_data, 'LineWidth', 2);
hold off;
title('Comparison of Eccentricity: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('Eccentricity');

subplot(2, 3, 3);
plot(tspan_y, i_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, i_data, 'LineWidth', 2);
hold off;
title('Comparison of Inclination: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('Inclination');

subplot(2, 3, 4);
plot(tspan_y, Omega_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, Omega_data, 'LineWidth', 2);
hold off;
title('Comparison of Omega: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('Omega');

subplot(2, 3, 5);
plot(tspan_y, omega_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, omega_data, 'LineWidth', 2);
hold off;
title('Comparison of omega: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('omega');

subplot(2, 3, 6);
plot(tspan_y, Theta_eval, 'LineWidth', 2);
hold on;
plot(tspan_y, Theta_data, 'LineWidth', 2);
hold off;
title('Comparison of True Anomaly: Evaluated data vs. Real data');
legend('Evaluated data', 'Real data');
xlabel('Time [years]');
ylabel('True Anomaly');


figure('Name','Evolution of Keplerian elements relative error between Evaluated and Real data','NumberTitle','off')
subplot(2,3,1)
semilogy(tspan_y, rel_error_a, 'LineWidth', 1)
title('semi major axis')

subplot(2,3,2)
semilogy(tspan_y, rel_error_e, 'LineWidth', 1)
title('eccentricity')

subplot(2,3,3)
semilogy(tspan_y, rel_error_i, 'LineWidth', 1)
title('inclination')

subplot(2,3,4)
semilogy(tspan_y, rel_error_Omega, 'LineWidth', 1)
title('Omega')

subplot(2,3,5)
semilogy(tspan_y, rel_error_omega, 'LineWidth', 1)
title('omega')

subplot(2,3,6)
semilogy(tspan_y, rel_error_th, 'LineWidth', 1)
title('true anomaly')
end