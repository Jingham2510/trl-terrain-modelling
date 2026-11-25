use std::ops::Sub;

use nalgebra::{DMatrix, DVector, Dyn, VecStorage};
///Estimates the output terrain based on a trajectory and modifies the trajectory to get closer to a desired trajectory

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::{terrain_model::{TerrainModel, TerrainSim}, tool::ToolShape, trajectory_optimiser::error_calc};

extern crate nalgebra as na;
use na::{Vector, Matrix};

use rand;
use rand_distr::{Distribution, Normal};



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




    //NOTE: Does the optimiser want to be a neural network? Does that even make sense? How would it be trained?
    //Do we want to use a genetic algorithm? i.e. run 15 in parallel and take the best? 
    //Could you do a voronoi diagram and mutate the points that sit within a region of error?

    //Strategy planning
    //Each point keeps a total sum of the error of the cells which are closest to it
    //If a point has low error - don't change it?
    //If a point has high error - mutate it?
    


    ///Runs a simulation of the given trajectory and return a fitness score
    fn test_trajectory(&mut self, new_traj : Vec<[f32;3]>) -> f32{

        
        //Reset the simulation
        self.soil_sim.reset(new_traj, self.traj_interpolation, self.initial_map.clone());

        //Run the simulation
        self.soil_sim.simulate(None);

         //Get the output heightmap
        let out_map = self.soil_sim.get_map();

        //Compare the heightmaps 
        let diff_map = self.desired_map.clone() - out_map;

        //Return the error
        error_calc::l2_norm(diff_map)


    }


    ///An implementation of pure CMA-ES
    /// Apapted from the psuedocode and matlab code provided here
    /// https://arxiv.org/pdf/1604.00772
    /// Used for optimising trajectories
    pub fn pure_cmaes(&mut self) -> Result<Vec<[f32;3]>, anyhow::Error>{


        //Optimisation constants
        const INIT_STEP_SIZE : f32 = 0.5;
        const TARG_ERR : f32 = 1e-9;
        const MAX_ITER : usize = 10000;
    

        //Numer of trajectory coordinates to optimise (3 points per trajectory point)
        let N = self.trajectory.len() * 3;

        //Initial objective trajectory - flatten into a 1d array
        let flattened_trajectory : Vec<f32> = self.trajectory.clone().into_iter().flatten().collect();
        let mut xmean =  DVector::from(flattened_trajectory);
        

        //Selection parameter setting-------------------

        //Initial step size
        let mut step_size = INIT_STEP_SIZE;

        //Set the population size
        let pop_size = (4.0 + (3.0 * (N as f32).log(std::f32::consts::E)).floor()) as usize;

        //Set the number of selected search points
        let parent_size : usize = pop_size/2;

        //Set the weights and collapse them into a column vector
        let weights : Vec<f32> = vec![0.0; parent_size].into_iter().enumerate().map(|(i, _)|{
                (parent_size as f32+ 0.5).log(std::f32::consts::E) - (i as f32 + 1.0).log(std::f32::consts::E)
            }).collect(); 
        let mut weights = Vector::from(weights);

        //Normalise the weights
        let weight_sum = weights.sum();
        weights = weights / weight_sum;
        
        //Set the variance effective selection mass for the mean (weight sum squared / the weights squared then summed)
        let mut eff_selection_size = weight_sum.powi(2) / (weights.map(|x|{x.powi(2)})).sum();
        
        
        //Adaption paramater setting---------------------------

        //Rank one decay rate
        let mut r1_decay_rate = (4.0 + eff_selection_size/N as f32)/(N as f32 + 4.0 + 2.0*eff_selection_size/N as f32);
        
        //Decay rate for the cumulation path for step-size control   
        let mut step_size_decay_rate = (eff_selection_size + 2.0)/(N as f32 + eff_selection_size + 5.0);

        //Learning rate for rank-one update
        let mut r1_learning_rate = 2.0/((N as f32 + 1.3).powi(2) + eff_selection_size);

        //Learning rate for rank-mu (parent) updates
        let mut parent_learning_rate = (1.0-r1_learning_rate).min( (2.0*(eff_selection_size-2.0 + 1.0/eff_selection_size))/((N as f32 +2.0).powi(2) + 2.0*eff_selection_size/2.0));

        //Step size damping
        let mut step_size_damping = 1.0 + 2.0*(0.0_f32).max(((eff_selection_size-1.0)/(N as f32 + 1.0)).sqrt() - 1.0) + step_size_decay_rate;

        //Initialise internal strategy parameters and constants-----------------------
        
        //Evolution paths for C and sigma
        let mut c_evolution_path = DVector::<f32>::zeros(N);

        let mut step_size_evolution_path = DVector::<f32>::zeros(N);

        //Defines the coordinate system
        let mut B  = DMatrix::<f32>::identity(N, N);

        //Defines the scaling
        let mut D  = DMatrix::<f32>::identity(N, N);
        
        //The covariance matrix (the C in CMA-ES)
        let mut C = &B*&D*((&B*&D).transpose());

        //Initial eigen value as timestep 0 (due to identity initilisations)
        let mut eigenval= 0;

        //Expected value of ||N(0,I)|| = norm(randn(N,1))
        let mut expectation = (N as f32).sqrt() * (1.0-(1.0/4.0*N as f32) + 1.0/((21.0*(N as f32).powi(2))));
        

        //-----------------optimisation loop-----------------------------
        //TOOD: This can be optimised by reusing vectors instead of reallocation every loop
        //TODO: Parallelising this shouldn't be too bad 
        //In the offspring generation step - compute multiple sets at the same time (although this could overburden the cpu)
        let mut iteration_count = 0;


        //The randomly generated normallly distributed vector
        let mut norm_dist_matrix = DMatrix::<f32>::zeros(pop_size, N);
        
        //The vector that contains the mutated values
        let mut mutation_matrix = DMatrix::<f32>::zeros(pop_size, N);

        //The fitness measurement
        let mut fitnesses  = Vec::<f32>::with_capacity(N);

        //Create the standard normal distribution
        let normal_dist = Normal::new(0.0, 1.0).expect("Failed to create normal distribution");
    

        while iteration_count < MAX_ITER{

            //Empty the fitnesses
            fitnesses.clear();

            //Generate and evaluate offspring=======

            //Generate the normal distributions
            for mut col in norm_dist_matrix.column_iter_mut(){
                //Generate the distribution for this column
                let genned : Vec<f32> = vec![0; pop_size].iter().map(|_|{
                  normal_dist.sample(&mut rand::rng())
                }).collect();                
                col.copy_from_slice(&genned); 
            }

            //Generate the mutations
            for (i, mut col) in mutation_matrix.column_iter_mut().enumerate(){
                //Generate the distribution for this column
                let mutated  = &xmean + step_size *(&B*&D * norm_dist_matrix.row(i));            
                col.copy_from(&mutated); 
            }

            for row in mutation_matrix.clone().row_iter(){

                let mut temp : Vec<f32> = row.iter().copied().collect();

                //Collate each trajectory into its 3D points
                //Can cheat because we know that the arrays have the same alignment
                let mutated_traj : Vec<[f32;3]> = unsafe{
                    let (ptr, len, cap) = (temp.as_mut_ptr(), temp.len(), temp.capacity());
                    Vec::from_raw_parts(ptr.cast(), len /3, cap/3)
                };

                //Assess the mutated trajectories fitness (score) -- simulate the result
                fitnesses.push(self.test_trajectory(mutated_traj));
            }

            //Sort by fitness (score - lower fitness means less error)        
            //Also sort the indexes - we can cheat this by storing the index of the fitness alongside the fitness

            let mut zipped : Vec<(usize, f32)> = fitnesses.clone().into_iter().enumerate().map(|(i, fitness)| {
                (i, fitness)
            }).collect();

            zipped.sort_unstable_by(|a, b|{
                (a.1).total_cmp(&b.1)
            });

            //Destruct the indices and the fitnesses
            let mut indexes = vec![];
            fitnesses.clear();

            for fitness in zipped{
                indexes.push(fitness.0);
                fitnesses.push(fitness.1);
            }           

            //Compute new weighted mean(s)
            xmean = mutation_matrix * &weights;
            let zmean = norm_dist_matrix * &weights;

            //Update the evolution paths
            step_size_evolution_path = (1.0 - step_size_damping) * step_size_evolution_path + ((step_size_damping * (2.0-step_size_damping) * eff_selection_size).sqrt()) * (&B*&zmean);
            
            //Determine whether the rank one update decay is included
            let hsig = step_size_evolution_path.norm()/ (1.0 - (1.0 - step_size_damping).powf(2.0*iteration_count as f32/pop_size as f32)).sqrt()/expectation < 1.4+ 2.0/(N as f32 + 1.0);

            c_evolution_path = (1.0-r1_decay_rate) * c_evolution_path;
            if hsig{
               c_evolution_path += (r1_decay_rate*(2.0-r1_decay_rate) * eff_selection_size).sqrt() * (&B*&D*&zmean);
            }

            //Adapt the covariance matrix


            //Adapt the step size


            //Update B and D from C


            //If target is close enough (quit)

            //Escpae flat fitness


           
            //Print the stats


            iteration_count += 1;


        }


        //Print the stats

        //Return the best generated trajectory


        todo!()
    }


}


