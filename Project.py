from vpython import *
import numpy as np
import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from Definitions import *

#vpython simulation scene and objects: Earth, Jupiter, and Asteroid Simulation
scene = canvas(title='Earth, Jupiter, and Elliptical Asteroid Simulation', width=600, height=600, background=color.black, fullscreen=False)
sun = sphere(pos=sun_pos_vec, radius=6.96e10, color=color.yellow, make_trail = True, retain=100)  # Sun, raised for visibility
earth = sphere(pos=earth_pos_vec, radius=6.371e8, color=color.green, make_trail=True, retain=100)  # Earth
jupiter = sphere(pos=jupiter_pos_vec, radius=6.991e9, color=color.orange, make_trail=True, retain=1000)  # Jupiter
asteroid = sphere(pos=asteroid_pos_vec, radius=4.73e8, color=color.gray(0.5), make_trail=True, retain=10000)  # Asteroid
#item = sphere(pos=vector(0,1e5,0), radius=1e9, color=color.red, make_trail=True, retain=1000)  # Reference point at origin


print(scene.objects)
# Moving the objects:
while True:
    rate(100)
    
    earth_pos_vec, earth_vel_vec, te = earth_rk4(earth_pos_vec, earth_vel_vec, jupiter_pos_vec, asteroid_pos_vec, te, e_dt)
    earth.pos = earth_pos_vec
    
    jupiter_pos_vec, jupiter_vel_vec, tj = jupiter_rk4(jupiter_pos_vec, jupiter_vel_vec, earth_pos_vec, asteroid_pos_vec, tj, j_dt)
    jupiter.pos = jupiter_pos_vec
    
    asteroid_pos_vec, asteroid_vel_vec, ta = asteroid_rk4(asteroid_pos_vec, asteroid_vel_vec, earth_pos_vec, jupiter_pos_vec, ta, a_dt)
    asteroid.pos = asteroid_pos_vec