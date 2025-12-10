from vpython import *
import numpy as np

# Physical Constants
G = 6.6743e-11  # Gravitational constant
M = 1.989e30 
#M = 0 # Mass of the Sun (kg)
me = 5.972e24  # Mass of the Earth (kg)
mj = 1.898e27  # Mass of Jupiter (kg)

# Initial positions (in meters)
starting_radius_earth = 149.6e9  # AU to meters
starting_radius_jupiter = 778.5e9  # AU to meters (roughly 5.2 AU)
starting_radius_sun = 0  # the sun is the center

# Initial position vectors
earth_pos_vec = vector(0, starting_radius_earth, 0)
jupiter_pos_vec = vector(0, starting_radius_jupiter, 0)
sun_pos_vec = vector(0, starting_radius_sun, 0)

#res stuff for asteroid
#ma = 1e14  # Mass of the asteroid (kg)
#initial_theta_asteroid = np.radians(60)  
#starting_radius_asteroid = 3.36e11  # AU to meters (roughly 2.25 AU)
#asteroid_pos_vec = vector(starting_radius_asteroid, 0, 0)
#av = 20000  # Asteroid's orbital velocity (example)
#asteroid_vel_vec = vector(0, av, 0)

#Trojan at L4 values for asteroid
#ma = 1e15  # Mass of the asteroid (kg)
#initial_theta_asteroid = np.radians(60)  
#starting_radius_asteroid = 7.7e11  # AU to meters (roughly 5.2 AU)
#asteroid_pos_vec = vector(starting_radius_asteroid*np.cos(initial_theta_asteroid), starting_radius_asteroid*np.sin(initial_theta_asteroid), 0)
#av = 13000  # Asteroid's orbital velocity (example)
#asteroid_vel_vec = vector(- av * np.sin(initial_theta_asteroid), av * np.cos(initial_theta_asteroid), 0)

#Highly elliptical for asteroid
ma = 1e13  # Mass of the asteroid (kg)
initial_theta_asteroid = np.radians(15)  
starting_radius_asteroid = 2.1e11  # AU to meters (roughly 2.25 AU)
asteroid_pos_vec = vector(0, starting_radius_asteroid*np.cos(initial_theta_asteroid), starting_radius_asteroid*np.sin(initial_theta_asteroid))
av = 31000  # Asteroid's orbital velocity (example)
asteroid_vel_vec = vector(0, av, 0)


# Initial velocities (in meters per second)
ev = 29.78e3  # Earth's orbital velocity
jv = 13.07e3  # Jupiter's orbital velocity
sv = 0  # Sun's velocity

# Velocity vectors
earth_vel_vec = vector(-ev, 0, 0)
jupiter_vel_vec = vector(-jv, 0, 0)
sun_vel_vec = vector(0, sv, 0)

# Initial times
te = 0
tj = 0
ta = 0
ts = 0

# Time steps
e_dt = 60*60*24
j_dt = 60*60*24
a_dt = 60*60*24
s_dt = 60*60*24

# Acceleration functions <--- these are very wrong
def earth_accel(earth_r, jupiter_r, asteroid_r):
    """Calculate Earth's acceleration due to Sun, Jupiter, and asteroid"""
    return (-G*M*earth_r/mag(earth_r)**3) + (-G*mj*jupiter_r/mag(jupiter_r)**3) + (-G*ma*asteroid_r/mag(asteroid_r)**3)

def jupiter_accel(earth_r, jupiter_r, asteroid_r):
    """Calculate Jupiter's acceleration due to Sun, Earth, and asteroid"""
    return (-G*M*jupiter_r/mag(jupiter_r)**3) + (-G*me*earth_r/mag(earth_r)**3) + (-G*ma*asteroid_r/mag(asteroid_r)**3)

def asteroid_accel(earth_r, jupiter_r, asteroid_r):
    """Calculate asteroid's acceleration due to Sun, Earth, and Jupiter"""
    return (-G*M*asteroid_r/mag(asteroid_r)**3) + (-G*me*earth_r/mag(earth_r)**3) + (-G*mj*jupiter_r/mag(jupiter_r)**3)


# RK4 Integration functions
def earth_rk4(earth_pos_vec, earth_vel_vec, jupiter_pos_vec, asteroid_pos_vec, te, e_dt):
    """RK4 integration for Earth"""
    
    k1 = earth_vel_vec
    
    l1 = earth_accel(earth_pos_vec, jupiter_pos_vec - earth_pos_vec, asteroid_pos_vec - earth_pos_vec)
    
    k2 = earth_vel_vec + 0.5*l1*e_dt
    l2 = earth_accel(earth_pos_vec + 0.5*k1*e_dt, (jupiter_pos_vec - earth_pos_vec) + 0.5*k1*e_dt, (asteroid_pos_vec - earth_pos_vec) + 0.5*k1*e_dt)
    
    k3 = earth_vel_vec + 0.5*l2*e_dt
    l3 = earth_accel(earth_pos_vec + 0.5*k2*e_dt, (jupiter_pos_vec - earth_pos_vec) + 0.5*k2*e_dt, (asteroid_pos_vec - earth_pos_vec) + 0.5*k2*e_dt)
    
    k4 = earth_vel_vec + l3*e_dt
    l4 = earth_accel(earth_pos_vec + k3*e_dt, (jupiter_pos_vec - earth_pos_vec) + 0.5*k3*e_dt, (asteroid_pos_vec - earth_pos_vec) + 0.5*k3*e_dt)
    
    earth_pos_vec += (k1 + 2*k2 + 2*k3 + k4)*e_dt/6
    earth_vel_vec += (l1 + 2*l2 + 2*l3 + l4)*e_dt/6
    
    te += e_dt
    
    return earth_pos_vec, earth_vel_vec, te

def jupiter_rk4(jupiter_pos_vec, jupiter_vel_vec, earth_pos_vec, asteroid_pos_vec, tj, j_dt):
    """RK4 integration for Jupiter"""
    
    k1 = jupiter_vel_vec
    
    l1 = jupiter_accel(earth_pos_vec - jupiter_pos_vec, jupiter_pos_vec, asteroid_pos_vec - jupiter_pos_vec)
    
    k2 = jupiter_vel_vec + 0.5*l1*j_dt
    l2 = jupiter_accel((earth_pos_vec - jupiter_pos_vec) + 0.5*k1*j_dt, jupiter_pos_vec + 0.5*k1*j_dt, (asteroid_pos_vec - jupiter_pos_vec) + 0.5*k1*j_dt)
    
    k3 = jupiter_vel_vec + 0.5*l2*j_dt
    l3 = jupiter_accel((earth_pos_vec - jupiter_pos_vec) + 0.5*k2*j_dt, jupiter_pos_vec + 0.5*k2*j_dt, (asteroid_pos_vec - jupiter_pos_vec) + 0.5*k2*j_dt)
    
    k4 = jupiter_vel_vec + l3*j_dt
    l4 = jupiter_accel((earth_pos_vec - jupiter_pos_vec) + 0.5*k3*j_dt, jupiter_pos_vec + k3*j_dt, (asteroid_pos_vec - jupiter_pos_vec) + 0.5*k3*j_dt)
    
    jupiter_pos_vec += (k1 + 2*k2 + 2*k3 + k4)*j_dt/6
    jupiter_vel_vec += (l1 + 2*l2 + 2*l3 + l4)*j_dt/6
    
    tj += j_dt
    
    return jupiter_pos_vec, jupiter_vel_vec, tj

def asteroid_rk4(asteroid_pos_vec, asteroid_vel_vec, earth_pos_vec, jupiter_pos_vec, ta, a_dt):
    """RK4 integration for asteroid"""
    
    k1 = asteroid_vel_vec
    
    l1 = asteroid_accel(earth_pos_vec - asteroid_pos_vec, jupiter_pos_vec - asteroid_pos_vec, asteroid_pos_vec)
    
    k2 = asteroid_vel_vec + 0.5*l1*a_dt
    l2 = asteroid_accel((earth_pos_vec - asteroid_pos_vec) + 0.5*k1*a_dt, (jupiter_pos_vec - asteroid_pos_vec) + 0.5*k1*a_dt, asteroid_pos_vec + 0.5*k1*a_dt)
    
    k3 = asteroid_vel_vec + 0.5*l2*a_dt
    l3 = asteroid_accel((earth_pos_vec - asteroid_pos_vec) + 0.5*k2*a_dt, (jupiter_pos_vec - asteroid_pos_vec) + 0.5*k2*a_dt, asteroid_pos_vec + 0.5*k2*a_dt)
    
    k4 = asteroid_vel_vec + l3*a_dt
    l4 = asteroid_accel((earth_pos_vec - asteroid_pos_vec) + 0.5*k3*a_dt, (jupiter_pos_vec - asteroid_pos_vec) + 0.5*k3*a_dt, asteroid_pos_vec + k3*a_dt)
    
    asteroid_pos_vec += (k1 + 2*k2 + 2*k3 + k4)*a_dt/6
    asteroid_vel_vec += (l1 + 2*l2 + 2*l3 + l4)*a_dt/6
    
    ta += a_dt
    
    return asteroid_pos_vec, asteroid_vel_vec, ta
