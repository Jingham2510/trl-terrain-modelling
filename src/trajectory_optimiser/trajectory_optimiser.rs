use std::ops::Sub;

///Estimates the output terrain based on a trajectory and modifies the trajectory to get closer to a desired trajectory

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::{terrain_model::{TerrainModel, TerrainSim}, tool::ToolShape, trajectory_optimiser::error_calc};



///The trajectory optimiser
pub struct TrajectoryOptimiser{

    ///The starting soil map
    initial_map : Heightmap,
    ///The desired output
    desired_map : Heightmap,

    ///The current trajectory
    trajectory : Vec<[f32;3]>,

    ///The current number of interpolation steps
    traj_interpolation : Option<isize>,

    ///The current terrain sim
    soil_sim : TerrainSim,

}

impl TrajectoryOptimiser{

    ///Create an instance of the optimiser
    pub fn intialise(initial_map : Heightmap, desired_map : Heightmap, initial_trajectory : Vec<[f32;3]>, interpolation_steps : Option<isize>, model : TerrainModel, tool : ToolShape) -> Result<Self, anyhow::Error>{

        //Create the terrain simulator
        let soil_sim = TerrainSim::initialise(initial_map.clone(), tool, model, initial_trajectory.clone(), interpolation_steps);


        Ok(
            Self { 
                initial_map, 
                desired_map, 
                trajectory: initial_trajectory, 
                traj_interpolation: interpolation_steps, 
                soil_sim
            }
        )
    }


    ///Optimise the trajectory
    pub fn run(&mut self, min_err : f32, max_iterations : usize) -> Result<Vec<[f32;3]>, anyhow::Error>{


        //Do an initial simulation to check the error
        let mut curr_err = self.sim_error();
    

        let mut iterations = 0;

        //Optimisation loop
        while curr_err > min_err && iterations < max_iterations{
            
            //Modify the trajectory 
            //self.trajectory =;
            self.soil_sim.set_trajectory(self.trajectory.clone(), self.traj_interpolation);         

            //Set the map back to the intial map
            self.soil_sim.set_map(self.initial_map.clone());


            //Do a simulation step and get the error
            curr_err = self.sim_error();

            //Update states and inform user  
            println!("Iteration: {} - Current error:{}", iterations, curr_err);

            iterations += 1;
        }
    
        Ok(self.trajectory.clone())

    }


    ///Do an optimisation step
    pub fn sim_error(&mut self) -> f32{

        //Run the simulator
        self.soil_sim.simulate(None);

        //Get the output heightmap
        let out_map = self.soil_sim.get_map();

        //Compare the heightmaps 
        let diff_map = self.desired_map.clone() - out_map;

        //Return the error - how do we want to calculate this? 
        error_calc::l2_norm(diff_map)
    }

    //NOTE: Does the optimiser want to be a neural network? Does that even make sense? How would it be trained?
    //Do we want to use a genetic algorithm? i.e. run 15 in parallel and take the best? 
    //Could you do a voronoi diagram and mutate the points that sit within a region of error?

    //Strategy planning
    //Each point keeps a total sum of the error of the cells which are closest to it
    //If a point has low error - don't change it?
    //If a point has high error - mutate it?
    
}


