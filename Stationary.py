import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# Constants (in AU, years, solar masses)
G = 4 * np.pi**2  # AU^3 / (yr^2 * solar mass)
M_sun = 1.0
M_earth = 3.003e-6
M_jupiter = 9.545e-4

# Orbital radii (AU) and periods (yr)
r_earth = 1.0
r_jupiter = 5.2
T_earth = 1.0
T_jupiter = 11.86

# Circular orbit positions
def planet_position(t, r, T):
    theta = 2 * np.pi * t / T
    return r * np.cos(theta), r * np.sin(theta)

# Acceleration on asteroid
def acceleration(t, state):
    x, y, vx, vy = state
    ax, ay = 0, 0

    # Earth position
    xE, yE = planet_position(t, r_earth, T_earth)
    dxE, dyE = x - xE, y - yE
    rE3 = (dxE**2 + dyE**2)**1.5
    ax -= G * M_earth * dxE / rE3
    ay -= G * M_earth * dyE / rE3

    # Jupiter position
    xJ, yJ = planet_position(t, r_jupiter, T_jupiter)
    dxJ, dyJ = x - xJ, y - yJ
    rJ3 = (dxJ**2 + dyJ**2)**1.5
    ax -= G * M_jupiter * dxJ / rJ3
    ay -= G * M_jupiter * dyJ / rJ3

    return [vx, vy, ax, ay]

# Initial asteroid state (position and velocity)
x0, y0 = 1.5, 0.0
vx0, vy0 = 0.0, 5.5  # Adjust to tune trajectory
state0 = [x0, y0, vx0, vy0]

# Time span (in years)
t_span = (0, 5)
t_eval = np.linspace(*t_span, 5000)

# Integrate
sol = solve_ivp(acceleration, t_span, state0, t_eval=t_eval, rtol=1e-9)

# Plot
plt.figure(figsize=(8, 8))
plt.plot(sol.y[0], sol.y[1], label='Asteroid', color='black')
earth_traj = np.array([planet_position(t, r_earth, T_earth) for t in t_eval])
jupiter_traj = np.array([planet_position(t, r_jupiter, T_jupiter) for t in t_eval])
plt.plot(earth_traj[:, 0], earth_traj[:, 1], label='Earth', color='blue')
plt.plot(jupiter_traj[:, 0], jupiter_traj[:, 1], label='Jupiter', color='orange')
plt.scatter(0, 0, color='yellow', label='Sun', s=100, edgecolor='k')
plt.xlabel('x [AU]')
plt.ylabel('y [AU]')
plt.axis('equal')
plt.legend()
plt.title('Asteroid Trajectory with Jupiter and Earth')
plt.grid(True)
plt.show()
