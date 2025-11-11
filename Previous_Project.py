from vpython import *
import numpy as np

G = 6.6743e-11  # Gravitational constant
M = 1.989e30  # Mass of the Sun (kg)

me = 5.972e24  # Mass of the Earth (kg)
#me = 5.972e28  # Mass of the Earth (kg) upped to see how the mass of Earth affected the Rocket's orbit
#me = 5.972e27  #just the right amount of mass
mr = 6.8e4 #Mass of the rocket (kg)

# initial positions
starting_radius_earth = 149.6e9  # distance btwn Earth and Sun (m)
starting_radius_sun = 0 # the sun is the center for this(m)
starting_radius_rocket = 149.6e9 + 6.4e6 #the distance btwn the rocket and the sun (m)
# rocket starting radius is +earths radius because it comes from earths surface

# initial position vectors
earth_pos_vec = vector(0,starting_radius_earth,0)
sun_pos_vec = vector(0,starting_radius_sun,0)
rocket_pos_vec = vector(0,starting_radius_rocket,0)

# initial velocities in meters per second
ev = 29.78e3
sv = 0
#rv = 41.08e3 # this escape sun's gravity...oops
rv = 8e3 + 29.78e3

# velocities vectors
earth_vel_vec = vector(ev,0,0)
sun_vel_vec = vector(0,sv,0)
#rocket_vel_vec = vector(rv,0,0) #launches @ 180 degrees (antiparallel to earth)
rocket_vel_vec = vector(rv*cos((sqrt(2))/2),rv*sin((sqrt(2))/2),0) #launches @ 45 degrees 

# Initial times
te = 0
ts = 0
tr = 0

# Time Steps
e_dt = 60*60*24
s_dt = 60*60*24
r_dt = 60*60*24

# defining accelerations
def earth_accel(r1, r2):
    return (-G*M*r1/mag(r1)**3)+(-G*mr*(r2)/mag(r2)**3)

def rocket_accel(r1, r2):
    return (-G*M*r1/mag(r1)**3)+(-G*me*(r2)/mag(r2)**3)

#defining RK4 for earth
def earth_rk4(earth_pos_vec, earth_vel_vec, te, e_dt): #4RK as a function for earth
    
    k1 = earth_vel_vec
    
    l1 = earth_accel(earth_pos_vec, rocket_pos_vec - earth_pos_vec)
    
    k2 = earth_vel_vec + 0.5*l1*e_dt
    
    l2 = earth_accel(earth_pos_vec + 0.5*k1*e_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k1*e_dt)
    
    k3 = earth_vel_vec + 0.5*l2*e_dt
    
    l3 = earth_accel(earth_pos_vec + 0.5*k2*e_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k2*e_dt)
    
    k4 = earth_vel_vec + l3*e_dt
    
    l4 = earth_accel(earth_pos_vec + k3*e_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k3*e_dt)
    
    earth_pos_vec += (k1 + 2*k2 + 2*k3 + k4)*e_dt/6
   
    
    earth_vel_vec += (l1 + 2*l2 + 2*l3 + l4)*e_dt/6
    
    te += e_dt
    
    return earth_pos_vec, earth_vel_vec, te

#defining RK4 for the rocket
def rocket_rk4(rocket_pos_vec, rocket_vel_vec, tr, r_dt): #4RK as a function for rocket
    
    k1 = rocket_vel_vec
    
    l1 = rocket_accel(rocket_pos_vec, rocket_pos_vec - earth_pos_vec)
    
    k2 = rocket_vel_vec + 0.5*l1*r_dt
    
    l2 = rocket_accel(rocket_pos_vec + 0.5*k1*r_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k1*e_dt)
    
    k3 = rocket_vel_vec + 0.5*l2*r_dt
    
    l3 = rocket_accel(rocket_pos_vec + 0.5*k2*r_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k2*e_dt)
    
    k4 = rocket_vel_vec + l3*r_dt
    
    l4 = rocket_accel(rocket_pos_vec + k3*r_dt, (rocket_pos_vec - earth_pos_vec)+ 0.5*k3*e_dt)
    
    rocket_pos_vec += (k1 + 2*k2 + 2*k3 + k4)*r_dt/6
    
    rocket_vel_vec += (l1 + 2*l2 + 2*l3 + l4)*r_dt/6
    
    tr += r_dt
    
    return rocket_pos_vec, rocket_vel_vec, tr

#vpython simulation scene and objects: Correct Simulation 
scene = canvas(title='Earth Orbit With Rocket Simulation', width=600, height=600, background=color.black)
sun = sphere(pos=sun_pos_vec, radius=6.96e9, 
             color = color.yellow)#the sun, raised magnitude for visibility
earth = sphere(pos=earth_pos_vec, radius=5.96e9, color = color.green, make_trail = False, retain = 50)#the earth, 
                                                        #raised for visibility, blue shows up poorly
rocket = sphere(pos=rocket_pos_vec, radius=10e8, make_trail = True)

#moveing the objects:
while True:
    rate(100)
    
    earth_pos_vec, earth_vel_vec, te =  earth_rk4(earth_pos_vec, earth_vel_vec, te, e_dt)
    earth.pos = earth_pos_vec
    
    rocket_pos_vec, rocket_vel_vec, tr = rocket_rk4(rocket_pos_vec, rocket_vel_vec, tr, r_dt)
    rocket.pos = rocket_pos_vec