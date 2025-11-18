/* ADS_intercept_simulation.sce
   3D projectile simulation with interceptor missile from center
*/

/* ---------------- Parameters ---------------- */
g = 9.81;          // gravity (m/s^2)
R = 5;             // dome radius (m)
tau = 0.1;         // delay time before interception (s)
r  = 0.5;          // velocity retention factor after interception (0-1)

dt = 0.01;         // time step for simulation (s)
tmax = 10;         // maximum simulation time (s)

/* Interceptor System Parameters */
interceptor_speed = 50;        // interceptor missile speed (m/s)
interceptor_mass = 0.2;        // interceptor mass (kg)
processing_time = 0.05;        // data processing time (s)
interception_threshold = 0.2;  // successful interception distance (m)

/* Baseball parameters */
m_ball = 0.145;    // baseball mass (kg)

/* Initial conditions */
x0 = -10; y0 = 0; z0 = 1.5;    // launch coordinates (m)
v0 = 20;                       // initial velocity (m/s)
az_deg = 20;                   // horizontal angle (azimuth) in degrees
el_deg = 15;                   // vertical angle (elevation) in degrees

az = az_deg*%pi/180;
el = el_deg*%pi/180;

/* Initial velocity components */
vx0 = v0*cos(el)*cos(az);
vy0 = v0*cos(el)*sin(az);
vz0 = v0*sin(el);

/* ------------------ Nominal trajectory ------------------ */
discr = vz0^2 + 2*g*z0;
t_ground_nom = (vz0 + sqrt(discr))/g;
t_nom = linspace(0, min(t_ground_nom, tmax), ceil(min(t_ground_nom,tmax)/dt)+1);
x_nom = x0 + vx0*t_nom;
y_nom = y0 + vy0*t_nom;
z_nom = z0 + vz0*t_nom - 0.5*g*t_nom.^2;

/* ------------------ Simulation with interception ------------------ */
t = 0;
pos = [x0; y0; z0];
vel = [vx0; vy0; vz0];

list_t = [];
list_x = [];
list_y = [];
list_z = [];

entered = %f;
t_enter = -1;
t_intercept = -1;
intercepted = %f;

// Interceptor variables
interceptor_launched = %f;
interceptor_launch_time = -1;
interceptor_flight_time = -1;
interceptor_trajectory = [];
target_intercept_pos = [0, 0, 0];
new_velocity = [0, 0, 0];

// Variables for post-interception trajectory
post_intercept_x = [];
post_intercept_y = [];
post_intercept_z = [];
intercept_point = [0, 0, 0];
interceptor_direction = [0, 0, 0];

while (t <= tmax) & (pos(3) >= -0.1)
    list_t = [list_t t];
    list_x = [list_x pos(1)];
    list_y = [list_y pos(2)];
    list_z = [list_z pos(3)];

    dist = norm(pos);
    if (~entered) & (dist <= R) & (pos(3) >= 0) then
        entered = %t;
        t_enter = t;
        
        // Calculate interceptor flight time to current position
        distance_to_target = dist;
        interceptor_flight_time = distance_to_target / interceptor_speed;
        t_intercept = t_enter + processing_time + interceptor_flight_time;
    end

    // Launch interceptor and calculate interception
    if (entered) & (~intercepted) & (t >= t_enter + processing_time) & (~interceptor_launched) then
        interceptor_launched = %t;
        interceptor_launch_time = t;
        
        // Calculate interceptor direction to current ball position
        interceptor_direction = pos';
        if norm(interceptor_direction) > 0 then
            interceptor_direction = interceptor_direction / norm(interceptor_direction);
        end
        
        // Generate interceptor trajectory using numerical integration
        interceptor_trajectory = [];
        interceptor_pos = [0, 0, 0];
        interceptor_vel = interceptor_speed * interceptor_direction;
        flight_time = 0;
        
        while (flight_time <= interceptor_flight_time) & (norm(interceptor_pos) <= R*2)
            interceptor_trajectory = [interceptor_trajectory; interceptor_pos];
            interceptor_pos = interceptor_pos + interceptor_vel * dt;
            interceptor_vel(3) = interceptor_vel(3) - g * dt;
            flight_time = flight_time + dt;
        end
        
        // Set target position as the end of interceptor trajectory
        if length(interceptor_trajectory) > 0 then
            target_intercept_pos = interceptor_trajectory($, :);
        end
    end

    // Check for interception based on actual positions
    if (entered) & (~intercepted) & (interceptor_launched) then
        current_time_from_launch = t - interceptor_launch_time;
        if current_time_from_launch <= interceptor_flight_time then
            // Calculate current interceptor position
            interceptor_current_pos = interceptor_speed * interceptor_direction * current_time_from_launch;
            interceptor_current_pos(3) = interceptor_current_pos(3) - 0.5 * g * current_time_from_launch^2;
            
            // Check distance between ball and interceptor
            ball_pos = [pos(1), pos(2), pos(3)];
            distance_to_interceptor = norm(ball_pos - interceptor_current_pos);
            
            if distance_to_interceptor <= interception_threshold then
                // Interception occurred - save point and calculate new trajectory
                intercept_point = ball_pos;
                
                // Calculate new velocity using vector sum
                ball_velocity = [vel(1), vel(2), vel(3)];
                interceptor_velocity = interceptor_speed * interceptor_direction;
                
                // Vector sum of velocities (momentum conservation)
                total_mass = m_ball + interceptor_mass;
                new_vx = (m_ball * vel(1) + interceptor_mass * interceptor_velocity(1)) / total_mass;
                new_vy = (m_ball * vel(2) + interceptor_mass * interceptor_velocity(2)) / total_mass;
                new_vz = (m_ball * vel(3) + interceptor_mass * interceptor_velocity(3)) / total_mass;
                
                new_velocity = [new_vx, new_vy, new_vz];
                
                // Simulate post-interception trajectory
                post_intercept_time = t:dt:tmax;
                post_intercept_x = [];
                post_intercept_y = [];
                post_intercept_z = [];
                
                for k = 1:length(post_intercept_time)
                    if k <= length(post_intercept_time) then
                        delta_t = post_intercept_time(k) - t;
                        px = intercept_point(1) + new_vx * delta_t;
                        py = intercept_point(2) + new_vy * delta_t;
                        pz = intercept_point(3) + new_vz * delta_t - 0.5*g*delta_t^2;
                        
                        if pz >= -0.1 then
                            post_intercept_x = [post_intercept_x, px];
                            post_intercept_y = [post_intercept_y, py];
                            post_intercept_z = [post_intercept_z, pz];
                        else
                            break
                        end
                    end
                end
                
                intercepted = %t;
                t_intercepted_actual = t;
                
                // Update ball velocity and position for continuation
                vel = [new_vx, new_vy, new_vz];
            end
        end
    end

    // Update ball position
    pos = pos + vel*dt;
    vel(3) = vel(3) - g*dt;
    t = t + dt;

    if pos(3) <= 0 then
        list_t = [list_t t];
        list_x = [list_x pos(1)];
        list_y = [list_y pos(2)];
        list_z = [list_z pos(3)];
        break
    end
end

t_act = list_t;
x_act = list_x;
y_act = list_y;
z_act = list_z;

/* ------------------ Create hemispherical dome ------------------ */
theta = linspace(0, 2*%pi, 30);
phi = linspace(0, %pi/2, 15);

[Theta, Phi] = meshgrid(theta, phi);
X_dome = R * sin(Phi) .* cos(Theta);
Y_dome = R * sin(Phi) .* sin(Theta);
Z_dome = R * cos(Phi);

theta_base = linspace(0, 2*%pi, 50);
X_base = R * cos(theta_base);
Y_base = R * sin(theta_base);
Z_base = zeros(X_base);

/* ------------------ Plotting ------------------ */
scf(0); 
clf();

// Main 3D plot
subplot(2,2,1)

// Plot hemispherical dome
plot3d1(X_dome, Y_dome, Z_dome);
h_dome = gce();
h_dome.color_mode = -1;
h_dome.hiddencolor = 5;

// Plot circular base
plot3d(X_base, Y_base, Z_base);
h_base = gce();
h_base.color_mode = -1;
h_base.hiddencolor = 5;

// Plot trajectories using param3d for proper 3D
param3d(x_nom, y_nom, z_nom, 2);  // Nominal - blue

if intercepted then
    // Split trajectory into before and after interception
    intercept_idx = find(t_act >= t_intercepted_actual, 1);
    if ~isempty(intercept_idx) & intercept_idx > 1 then
        x_before = x_act(1:intercept_idx);
        y_before = y_act(1:intercept_idx);
        z_before = z_act(1:intercept_idx);
        
        param3d(x_before, y_before, z_before, 5);  // Before interception - red
        if ~isempty(post_intercept_x) then
            param3d(post_intercept_x, post_intercept_y, post_intercept_z, 3);  // After interception - green
        end
    end
else
    param3d(x_act, y_act, z_act, 5);  // Actual - red
end

// Plot interceptor trajectory if launched
if interceptor_launched & length(interceptor_trajectory) > 0 then
    param3d(interceptor_trajectory(:,1), interceptor_trajectory(:,2), interceptor_trajectory(:,3), 6);
end

// Add points using param3d
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        param3d([x_act(enter_idx)], [y_act(enter_idx)], [z_act(enter_idx)], -9);
    end
end

if intercepted then
    param3d([intercept_point(1)], [intercept_point(2)], [intercept_point(3)], -12);
end

// Plot center
param3d([0], [0], [0], -8);

a = gca();
a.rotation_angles = [60, 30];
a.data_bounds = [min([x_nom,x_act,-R])-1, min([y_nom,y_act,-R])-1, 0; 
                 max([x_nom,x_act,R])+1, max([y_nom,y_act,R])+1, max([z_nom,z_act,R])+2];
xtitle("3D View - With Interceptor Missile");
xlabel("X (m)"); ylabel("Y (m)"); zlabel("Z (m)");
if intercepted then
    legend(["Dome" "Base" "Nominal" "Before Intercept" "After Intercept" "Interceptor" "Entry" "Intercept" "Center"]);
else
    legend(["Dome" "Base" "Nominal" "Actual" "Entry" "Center"]);
end

// Top view (x-y)
subplot(2,2,2)
plot2d(x_nom, y_nom, style=2);  // Nominal - blue dashed

if intercepted then
    // Before interception
    plot2d(x_act, y_act, style=5);  // red
    // After interception  
    if ~isempty(post_intercept_x) then
        plot2d(post_intercept_x, post_intercept_y, style=3);    // green
    end
else
    plot2d(x_act, y_act, style=5);  // red
end

if interceptor_launched & length(interceptor_trajectory) > 0 then
    plot2d(interceptor_trajectory(:,1), interceptor_trajectory(:,2), style=6);  // interceptor
end

plot2d(X_base, Y_base, style=3);  // dome boundary
plot2d(0, 0, style=-9);  // center

// Add interception point in top view
if intercepted then
    plot2d(intercept_point(1), intercept_point(2), style=-12);  // interception point
end

// Add entry point
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        plot2d(x_act(enter_idx), y_act(enter_idx), style=-9);  // entry point
    end
end

a = gca();
a.data_bounds = [min([x_nom,x_act,-R])-1, min([y_nom,y_act,-R])-1; 
                 max([x_nom,x_act,R])+1, max([y_nom,y_act,R])+1];
xtitle("Top View (X-Y)");
xlabel("X (m)"); ylabel("Y (m)");
if intercepted then
    legend(["Nominal" "Before Intercept" "After Intercept" "Interceptor" "Dome" "Center" "Intercept" "Entry"]);
else
    legend(["Nominal" "Actual" "Dome" "Center" "Entry"]);
end

// Side view (x-z)
subplot(2,2,3)
plot2d(x_nom, z_nom, style=2);  // Nominal - blue dashed

if intercepted then
    // Before interception
    plot2d(x_act, z_act, style=5);  // red
    // After interception
    if ~isempty(post_intercept_x) then
        plot2d(post_intercept_x, post_intercept_z, style=3);    // green
    end
else
    plot2d(x_act, z_act, style=5);  // red
end

if interceptor_launched & length(interceptor_trajectory) > 0 then
    plot2d(interceptor_trajectory(:,1), interceptor_trajectory(:,3), style=6);  // interceptor
end

// Draw dome as semicircle in side view
theta_dome = linspace(0, %pi, 100);  // From 0 to 180 degrees
x_dome_side = R * cos(theta_dome);
z_dome_side = R * sin(theta_dome);
plot2d(x_dome_side, z_dome_side, style=3);  // dome semicircle

// Draw ground line
x_ground = linspace(-R-2, R+2, 50);
z_ground = zeros(x_ground);
plot2d(x_ground, z_ground, style=1);  // ground

// Add interception point in side view
if intercepted then
    plot2d(intercept_point(1), intercept_point(3), style=-12);  // interception point
end

// Add entry point
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        plot2d(x_act(enter_idx), z_act(enter_idx), style=-9);  // entry point
    end
end

a = gca();
a.data_bounds = [min([x_nom,x_act,-R-2]), -1; 
                 max([x_nom,x_act,R+2]), max([z_nom,z_act,R])+2];
xtitle("Side View (X-Z)");
xlabel("X (m)"); ylabel("Z (m)");
if intercepted then
    legend(["Nominal" "Before Intercept" "After Intercept" "Interceptor" "Dome" "Ground" "Intercept" "Entry"]);
else
    legend(["Nominal" "Actual" "Dome" "Ground" "Entry"]);
end

// ------------------ System and Results Text Display ------------------
subplot(2,2,4)
a = gca();
a.data_bounds = [0, 0; 1, 1];
a.axes_visible = "off";

// Create results text
results_text = [
"     === System Parameters ==="
"• Dome Radius: " + string(R) + " m"
"• Processing Time: " + string(processing_time) + " s"
"• Interceptor Speed: " + string(interceptor_speed) + " m/s"
"• Interceptor Mass: " + string(interceptor_mass) + " kg"
"• Baseball Mass: " + string(m_ball) + " kg"
""
"     === Initial Conditions ==="
"• Position: (" + string(x0) + ", " + string(y0) + ", " + string(z0) + ") m"
"• Velocity: " + string(v0) + " m/s"
"• Horizontal Angle: " + string(az_deg) + "°"
"• Vertical Angle: " + string(el_deg) + "°"
""
"     === Simulation Results ==="
];

if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        enter_pos = [x_act(enter_idx), y_act(enter_idx), z_act(enter_idx)];
        results_text = [results_text;
        "• Dome Entry: YES"
        "• Entry Time: " + string(round(t_enter*1000)/1000) + " s"
        "• Entry Position: (" + string(round(enter_pos(1)*100)/100) + ", " + ...
                          string(round(enter_pos(2)*100)/100) + ", " + ...
                          string(round(enter_pos(3)*100)/100) + ") m"];
    end
    
    if intercepted then
        results_text = [results_text;
        "• Interception: SUCCESSFUL"
        "• Interception Time: " + string(round(t_intercepted_actual*1000)/1000) + " s"
        "• Interceptor Flight Time: " + string(round(interceptor_flight_time*1000)/1000) + " s"
        "• Interception Position: (" + string(round(intercept_point(1)*100)/100) + ", " + ...
                          string(round(intercept_point(2)*100)/100) + ", " + ...
                          string(round(intercept_point(3)*100)/100) + ") m"
        "• New Velocity: (" + string(round(new_velocity(1)*100)/100) + ", " + ...
                          string(round(new_velocity(2)*100)/100) + ", " + ...
                          string(round(new_velocity(3)*100)/100) + ") m/s"];
    else
        results_text = [results_text;
        "• Interception: NOT TRIGGERED"];
    end
else
    min_dist = round(min(sqrt(x_act.^2 + y_act.^2 + z_act.^2))*100)/100;
    results_text = [results_text;
    "• Dome Entry: NO"
    "• Minimum Distance: " + string(min_dist) + " m"];
end

// Calculate trajectory statistics
max_height_nom = round(max(z_nom)*100)/100;
max_height_act = round(max(z_act)*100)/100;
range_nom = round((max(x_nom) - min(x_nom))*100)/100;
range_act = round((max(x_act) - min(x_act))*100)/100;

if intercepted & ~isempty(post_intercept_z) then
    max_height_post = round(max(post_intercept_z)*100)/100;
    if ~isempty(post_intercept_x) then
        range_post = round((max(post_intercept_x) - min(post_intercept_x))*100)/100;
    else
        range_post = 0;
    end
    results_text = [results_text;
    ""
    "     === Trajectory Statistics ==="
    "• Max Height (Nominal): " + string(max_height_nom) + " m"
    "• Max Height (Before): " + string(max_height_act) + " m"
    "• Max Height (After): " + string(max_height_post) + " m"
    "• Range (Nominal): " + string(range_nom) + " m"
    "• Range (Before): " + string(range_act) + " m"
    "• Range (After): " + string(range_post) + " m"];
else
    results_text = [results_text;
    ""
    "     === Trajectory Statistics ==="
    "• Max Height (Nominal): " + string(max_height_nom) + " m"
    "• Max Height (Actual): " + string(max_height_act) + " m"
    "• Range (Nominal): " + string(range_nom) + " m"
    "• Range (Actual): " + string(range_act) + " m"];
end

xstring(0.02, 0.95, "Interceptor System Results");
title_txt = gce();
title_txt.font_size = 3;
title_txt.font_style = 6;
title_txt.alignment = "left";

xstring(0.02, 0.85, results_text);
txt = gce();
txt.font_size = 2;
txt.text_box = [0, 0, 0.96, 0.9];
txt.alignment = "left";

a.auto_scale = "off";
a.tight_limits = "on";
a.margins = [0.05, 0.05, 0.05, 0.05];/* ------------------ Plotting ------------------ */
scf(0); 
clf();

// Main 3D plot
subplot(2,2,1)

// Plot hemispherical dome
plot3d1(X_dome, Y_dome, Z_dome);
h_dome = gce();
h_dome.color_mode = -1;
h_dome.hiddencolor = 5;

// Plot circular base
plot3d(X_base, Y_base, Z_base);
h_base = gce();
h_base.color_mode = -1;
h_base.hiddencolor = 5;

// Plot trajectories using param3d for proper 3D
param3d(x_nom, y_nom, z_nom, 2);  // Nominal - blue

if intercepted then
    // Split trajectory into before and after interception
    intercept_idx = find(t_act >= t_intercepted_actual, 1);
    if ~isempty(intercept_idx) & intercept_idx > 1 then
        x_before = x_act(1:intercept_idx);
        y_before = y_act(1:intercept_idx);
        z_before = z_act(1:intercept_idx);
        
        param3d(x_before, y_before, z_before, 5);  // Before interception - red
        if ~isempty(post_intercept_x) then
            param3d(post_intercept_x, post_intercept_y, post_intercept_z, 3);  // After interception - green
        end
    end
else
    param3d(x_act, y_act, z_act, 5);  // Actual - red
end

// Plot interceptor trajectory if launched
if interceptor_launched & length(interceptor_trajectory) > 0 then
    param3d(interceptor_trajectory(:,1), interceptor_trajectory(:,2), interceptor_trajectory(:,3), 6);
end

// Add points using param3d
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        param3d([x_act(enter_idx)], [y_act(enter_idx)], [z_act(enter_idx)], -9);
    end
end

if intercepted then
    param3d([intercept_point(1)], [intercept_point(2)], [intercept_point(3)], -12);
end

// Plot center
param3d([0], [0], [0], -8);

a = gca();
a.rotation_angles = [60, 30];
a.data_bounds = [min([x_nom,x_act,-R])-1, min([y_nom,y_act,-R])-1, 0; 
                 max([x_nom,x_act,R])+1, max([y_nom,y_act,R])+1, max([z_nom,z_act,R])+2];
xtitle("3D View - With Interceptor Missile");
xlabel("X (m)"); ylabel("Y (m)"); zlabel("Z (m)");
if intercepted then
    legend(["Dome" "Base" "Nominal" "Before Intercept" "After Intercept" "Interceptor" "Entry" "Intercept" "Center"]);
else
    legend(["Dome" "Base" "Nominal" "Actual" "Entry" "Center"]);
end

// Top view (x-y)
subplot(2,2,2)
plot2d(x_nom, y_nom, style=2);  // Nominal - blue dashed

if intercepted then
    // Before interception
    plot2d(x_act, y_act, style=5);  // red
    // After interception  
    if ~isempty(post_intercept_x) then
        plot2d(post_intercept_x, post_intercept_y, style=3);    // green
    end
else
    plot2d(x_act, y_act, style=5);  // red
end

if interceptor_launched & length(interceptor_trajectory) > 0 then
    plot2d(interceptor_trajectory(:,1), interceptor_trajectory(:,2), style=6);  // interceptor
end

plot2d(X_base, Y_base, style=3);  // dome boundary
plot2d(0, 0, style=-9);  // center

// Add interception point in top view
if intercepted then
    plot2d(intercept_point(1), intercept_point(2), style=-12);  // interception point
end

// Add entry point
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        plot2d(x_act(enter_idx), y_act(enter_idx), style=-9);  // entry point
    end
end

a = gca();
a.data_bounds = [min([x_nom,x_act,-R])-1, min([y_nom,y_act,-R])-1; 
                 max([x_nom,x_act,R])+1, max([y_nom,y_act,R])+1];
xtitle("Top View (X-Y)");
xlabel("X (m)"); ylabel("Y (m)");
if intercepted then
    legend(["Nominal" "Before Intercept" "After Intercept" "Interceptor" "Dome" "Center" "Intercept" "Entry"]);
else
    legend(["Nominal" "Actual" "Dome" "Center" "Entry"]);
end

// Side view (x-z)
subplot(2,2,3)
plot2d(x_nom, z_nom, style=2);  // Nominal - blue dashed

if intercepted then
    // Before interception
    plot2d(x_act, z_act, style=5);  // red
    // After interception
    if ~isempty(post_intercept_x) then
        plot2d(post_intercept_x, post_intercept_z, style=3);    // green
    end
else
    plot2d(x_act, z_act, style=5);  // red
end

if interceptor_launched & length(interceptor_trajectory) > 0 then
    plot2d(interceptor_trajectory(:,1), interceptor_trajectory(:,3), style=6);  // interceptor
end

// Draw dome as semicircle in side view
theta_dome = linspace(0, %pi, 100);  // From 0 to 180 degrees
x_dome_side = R * cos(theta_dome);
z_dome_side = R * sin(theta_dome);
plot2d(x_dome_side, z_dome_side, style=3);  // dome semicircle

// Draw ground line
x_ground = linspace(-R-2, R+2, 50);
z_ground = zeros(x_ground);
plot2d(x_ground, z_ground, style=1);  // ground

// Add interception point in side view
if intercepted then
    plot2d(intercept_point(1), intercept_point(3), style=-12);  // interception point
end

// Add entry point
if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        plot2d(x_act(enter_idx), z_act(enter_idx), style=-9);  // entry point
    end
end

a = gca();
a.data_bounds = [min([x_nom,x_act,-R-2]), -1; 
                 max([x_nom,x_act,R+2]), max([z_nom,z_act,R])+2];
xtitle("Side View (X-Z)");
xlabel("X (m)"); ylabel("Z (m)");
if intercepted then
    legend(["Nominal" "Before Intercept" "After Intercept" "Interceptor" "Dome" "Ground" "Intercept" "Entry"]);
else
    legend(["Nominal" "Actual" "Dome" "Ground" "Entry"]);
end

// ------------------ System and Results Text Display ------------------
subplot(2,2,4)
a = gca();
a.data_bounds = [0, 0; 1, 1];
a.axes_visible = "off";

// Create results text
results_text = [
"     === System Parameters ==="
"• Dome Radius: " + string(R) + " m"
"• Processing Time: " + string(processing_time) + " s"
"• Interceptor Speed: " + string(interceptor_speed) + " m/s"
"• Interceptor Mass: " + string(interceptor_mass) + " kg"
"• Baseball Mass: " + string(m_ball) + " kg"
""
"     === Initial Conditions ==="
"• Position: (" + string(x0) + ", " + string(y0) + ", " + string(z0) + ") m"
"• Velocity: " + string(v0) + " m/s"
"• Horizontal Angle: " + string(az_deg) + "°"
"• Vertical Angle: " + string(el_deg) + "°"
""
"     === Simulation Results ==="
];

if entered then
    enter_idx = find(t_act >= t_enter, 1);
    if ~isempty(enter_idx) then
        enter_pos = [x_act(enter_idx), y_act(enter_idx), z_act(enter_idx)];
        results_text = [results_text;
        "• Dome Entry: YES"
        "• Entry Time: " + string(round(t_enter*1000)/1000) + " s"
        "• Entry Position: (" + string(round(enter_pos(1)*100)/100) + ", " + ...
                          string(round(enter_pos(2)*100)/100) + ", " + ...
                          string(round(enter_pos(3)*100)/100) + ") m"];
    end
    
    if intercepted then
        results_text = [results_text;
        "• Interception: SUCCESSFUL"
        "• Interception Time: " + string(round(t_intercepted_actual*1000)/1000) + " s"
        "• Interceptor Flight Time: " + string(round(interceptor_flight_time*1000)/1000) + " s"
        "• Interception Position: (" + string(round(intercept_point(1)*100)/100) + ", " + ...
                          string(round(intercept_point(2)*100)/100) + ", " + ...
                          string(round(intercept_point(3)*100)/100) + ") m"
        "• New Velocity: (" + string(round(new_velocity(1)*100)/100) + ", " + ...
                          string(round(new_velocity(2)*100)/100) + ", " + ...
                          string(round(new_velocity(3)*100)/100) + ") m/s"];
    else
        results_text = [results_text;
        "• Interception: NOT TRIGGERED"];
    end
else
    min_dist = round(min(sqrt(x_act.^2 + y_act.^2 + z_act.^2))*100)/100;
    results_text = [results_text;
    "• Dome Entry: NO"
    "• Minimum Distance: " + string(min_dist) + " m"];
end

// Calculate trajectory statistics
max_height_nom = round(max(z_nom)*100)/100;
max_height_act = round(max(z_act)*100)/100;
range_nom = round((max(x_nom) - min(x_nom))*100)/100;
range_act = round((max(x_act) - min(x_act))*100)/100;

if intercepted & ~isempty(post_intercept_z) then
    max_height_post = round(max(post_intercept_z)*100)/100;
    if ~isempty(post_intercept_x) then
        range_post = round((max(post_intercept_x) - min(post_intercept_x))*100)/100;
    else
        range_post = 0;
    end
    results_text = [results_text;
    ""
    "     === Trajectory Statistics ==="
    "• Max Height (Nominal): " + string(max_height_nom) + " m"
    "• Max Height (Before): " + string(max_height_act) + " m"
    "• Max Height (After): " + string(max_height_post) + " m"
    "• Range (Nominal): " + string(range_nom) + " m"
    "• Range (Before): " + string(range_act) + " m"
    "• Range (After): " + string(range_post) + " m"];
else
    results_text = [results_text;
    ""
    "     === Trajectory Statistics ==="
    "• Max Height (Nominal): " + string(max_height_nom) + " m"
    "• Max Height (Actual): " + string(max_height_act) + " m"
    "• Range (Nominal): " + string(range_nom) + " m"
    "• Range (Actual): " + string(range_act) + " m"];
end

xstring(0.02, 0.95, "Interceptor System Results");
title_txt = gce();
title_txt.font_size = 3;
title_txt.font_style = 6;
title_txt.alignment = "left";

xstring(0.02, 0.85, results_text);
txt = gce();
txt.font_size = 2;
txt.text_box = [0, 0, 0.96, 0.9];
txt.alignment = "left";

a.auto_scale = "off";
a.tight_limits = "on";
a.margins = [0.05, 0.05, 0.05, 0.05];
