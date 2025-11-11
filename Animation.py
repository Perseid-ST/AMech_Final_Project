from vpython import *
import numpy as np
#Let's pray this doesn't kill my computer
# Constants
G = 4 * np.pi**2  # AU^3 / yr^2 / solar mass
M_earth = 3.003e-6
M_jupiter = 9.545e-4

# Orbital radii and periods
r_earth = 1.0
r_jupiter = 5.2
T_earth = 1.0
T_jupiter = 11.86

# VPython setup
scene = canvas(title="Asteroid Deflection by Jupiter", width=800, height=600)
sun = sphere(pos=vector(0,0,0), radius=0.1, color=color.yellow)
earth = sphere(radius=0.05, color=color.blue, make_trail=True)
jupiter = sphere(radius=0.1, color=color.orange, make_trail=True)
asteroid = sphere(radius=0.03, color=color.white, make_trail=True)

# Initial asteroid state
asteroid.pos = vector(1.5, 0, 0)
asteroid.velocity = vector(0, 5.5, 0)

# Time parameters
dt = 0.002  # years
t = 0
max_t = 5

def planet_position(r, T, t):
    theta = 2 * np.pi * t / T
    return vector(r * np.cos(theta), r * np.sin(theta), 0)

while t < max_t:
    rate(500)

    # Update planet positions
    earth.pos = planet_position(r_earth, T_earth, t)
    jupiter.pos = planet_position(r_jupiter, T_jupiter, t)

    # Gravitational acceleration
    def accel(body_pos, body_mass):
        r_vec = asteroid.pos - body_pos
        r_mag = mag(r_vec)
        return -G * body_mass * r_vec / r_mag**3

    a_earth = accel(earth.pos, M_earth)
    a_jupiter = accel(jupiter.pos, M_jupiter)
    a_total = a_earth + a_jupiter

    # Update asteroid motion
    asteroid.velocity += a_total * dt
    asteroid.pos += asteroid.velocity * dt

    t += dt
