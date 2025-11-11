from vpython import *
import numpy as np
import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from Definitions import *

scene = canvas(title='Earth, Jupiter, and Asteroid Simulation', width=600, height=600, background=color.black, fullscreen=False)
sun = sphere(pos=vector(0,0,0), radius=6.96e11, color=color.yellow)  # Sun, raised for visibility

while True:
    rate(100)