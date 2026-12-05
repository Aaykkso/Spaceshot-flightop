# Spaceshot-flightop

## Running the descent simulation

Run the simulation from the repository root as a module so Python can resolve
the `main` package imports:

```bash
python -m main.descent_sim
```

In VS Code, select **Python: Descent simulation** from the Run and Debug
configurations. Do not run `main/descent_sim.py` directly; direct file
execution does not put the repository root on Python's import path.

for ussa_only.py:
11/2/26:
Sim Update:
Using only the ussa1976 library I was able to make a time-wise recursive descent simulation. In other words, you input characteristics of the rocket (drag coefficient, dry mass, cross-sectional area, etc.) and a TIME step, and the simulation produces the rockets altitude, velocity, net force, etc. It is, however, quite inefficient.

For context, you need to understand how exactly ussa1976 works, since we had some misconceptions about it earlier. ussa1976 doesn't have a pre-determined altitude increment that it uses to interpolate. It can calculate atmospheric properties exactly according to the NASA formulas and any precise altitude. However, ussa1976 works by taking a numpy array of altitude inputs and spits out an array of atmospheric properties. If this numpy array input has altitude increments of 100m, you get atmospheric properties at 100m increments. You can choose whatever increment adjusting the numpy array input.

In "ussa_only.py", the program gets the air density at whatever altitude the rocket happens to be at, calculates net forces, and figures out how much the rocket falls in a specified time increment (e.g. step size of 1 second). It then repeats this process at the new altitude, etc.

What still needs work:
The ussa_only sim needs some work to be made more efficient because with a step size of 1 second it takes about 10 seconds to run. Multiply that by however many simulations we need for a monte carlo sim, and that adds up quick. Also, this sim is only for the "vertical component" of the descent. As of now, there's no drift calculation involved. It would also be nice to eventually plot the descent data using matplot, but for some reason matplot doesn't work well with github codespaces.

Most obviously, we still need to verify that I put in the physics equations correctly, that all units are correct, and that I accounted for everything descent-related.

In the github, look for descent_sim_output.csv to get an idea of how the simulation works. Keep in mind that it will only update in the github if someone makes a commit, even though the program automatically writes it. Currently,  it will show sim results for my completely guessed values for the rocket's physical characteristics (cross-sectional area, drag coefficient, dry mass, etc.) so don't assume that the current output is accurate to how our rocket is actually built. It should still give you a good idea of the process though.