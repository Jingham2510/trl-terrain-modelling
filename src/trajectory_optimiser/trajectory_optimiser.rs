
///Estimates the output terrain based on a trajectory and modifies the trajectory to get closer to a desired trajectory
use std::{io::Write, ops::Sub};

use nalgebra::{DMatrix, DVector, Dyn, SymmetricEigen, VecStorage, iter};
use rayon::prelude::*;

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::{terrain_model::{TerrainModel, TerrainSim}, tool::ToolShape, trajectory_optimiser::error_calc};

extern crate nalgebra as na;
use na::{Vector, Matrix};

use rand;
use rand_distr::{Distribution, Normal};



use std::fs::OpenOptions;
use tracing::{info, error};



///The trajectory optimiser
pub struct TrajectoryOptimiser{

    ///The starting soil map
    initial_map : Heightmap,
    ///The desired output
    desired_map : Heightmap,

    ///The current trajectory
    trajectory : Vec<[f64;3]>,

    ///The current number of interpolation steps
    traj_interpolation : Option<isize>,

    ///The current terrain sim
    soil_sim : TerrainSim,

}

impl TrajectoryOptimiser{

    ///Create an instance of the optimiser
    pub fn intialise(initial_map : Heightmap, desired_map : Heightmap, initial_trajectory : Vec<[f64;3]>, interpolation_steps : Option<isize>, model : TerrainModel, tool : ToolShape) -> Result<Self, anyhow::Error>{

        //Create the terrain simulator
        let mut soil_sim = TerrainSim::initialise(initial_map.clone(), tool, model, initial_trajectory.clone(), interpolation_steps);


        info!("Optimiser created");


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
    fn test_trajectory(&mut self, new_traj : Vec<[f64;3]>) -> f64{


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


        ///Runs a simulation of the given trajectory and return a fitness score
    fn par_test_trajectory(&self, sim: &mut TerrainSim, new_traj : Vec<[f64;3]>) -> f64{


        //Reset the simulation
        sim.reset(new_traj, self.traj_interpolation, self.initial_map.clone());

        //Run the simulation
        sim.simulate(None);

         //Get the output heightmap
        let out_map = sim.get_map();

        //Compare the heightmaps 

        let diff_map = self.desired_map.clone() - out_map;


        //Return the error
        error_calc::l2_norm(diff_map)

    }



    ///An implementation of pure CMA-ES
    /// Apapted from the psuedocode and matlab code provided here
    /// https://arxiv.org/pdf/1604.00772
    /// Used for optimising trajectories
    pub fn pure_cmaes(&mut self, debug_fp : Option<&str>) -> Result<Vec<[f64;3]>, anyhow::Error>{


        info!("CMA-ES setting up");

        //Optimisation constants
        const INIT_STEP_SIZE : f64 = 10.0; //10mm steps 
        const CELL_SIZE : f64 = 1.0;
        const TARG_ERR : f64 = 1e-7;
        const MAX_EVALS : usize = 20000;
        const STALE_LIMIT : usize = 10;

        let mut sim_template = self.soil_sim.clone();
        let mut fidelity_mode = 0;
        let mut sim_padding = 10;
        let mut sim_gain = 0.3;
        sim_template.set_erosion_padding(sim_padding);
        sim_template.set_erosion_gain(sim_gain);


        //Numer of trajectory coordinates to optimise (3 points per trajectory point)
        let N = self.trajectory.len() * 3;

        //Initial objective trajectory - flatten into a 1d array
        let flattened_trajectory : Vec<f64> = self.trajectory.clone().into_iter().flatten().collect();
        let mut xmean =  DVector::from(flattened_trajectory);
        

        //Selection parameter setting-------------------

        //Initial step size
        let mut step_size = INIT_STEP_SIZE;

        //Set the population size
        let pop_size = (4.0 + (3.0 * (N as f64).ln()).floor()) as usize;

        //Set the number of selected search points
        let parent_size : usize = pop_size/2;

        //Set the weights and collapse them into a column vector
        let weights : Vec<f64> = vec![0.0; parent_size].into_iter().enumerate().map(|(i, _)|{
                (parent_size as f64+ 0.5).ln() - (i as f64 + 1.0).ln()
            }).collect(); 
        let mut weights = DVector::from(weights);

        //Normalise the weights
        let weight_sum = weights.sum();
        weights = weights / weight_sum;
        
        //Set the variance effective selection mass for the mean (weight sum squared / the weights squared then summed)
        let eff_selection_size = 1.0 / (weights.map(|x|{x.powi(2)})).sum();
        
        
        //Adaption paramater setting---------------------------

        //Rank one decay rate
        let r1_decay_rate = (4.0 + eff_selection_size/N as f64)/(N as f64 + 4.0 + 2.0*eff_selection_size/N as f64);
        
        //Decay rate for the cumulation path for step-size control   
        let step_size_decay_rate = (eff_selection_size + 2.0)/(N as f64 + eff_selection_size + 5.0);

        //Learning rate for rank-one update
        let r1_learning_rate = 2.0/((N as f64 + 1.3).powi(2) + eff_selection_size);

        //Learning rate for rank-mu (parent) updates
        let parent_learning_rate = (1.0-r1_learning_rate).min( (2.0*(eff_selection_size-2.0 + 1.0/eff_selection_size))/((N as f64 +2.0).powi(2) + eff_selection_size));

        //Step size damping
        let step_size_damping = 1.0 + 2.0*(0.0_f64).max(((eff_selection_size-1.0)/(N as f64 + 1.0)).sqrt() - 1.0) + step_size_decay_rate;

        //Initialise internal strategy parameters and constants-----------------------
        
        //Evolution paths for C and sigma
        let mut c_evolution_path = DVector::<f64>::zeros(N);

        let mut step_size_evolution_path = DVector::<f64>::zeros(N);

        //Defines the coordinate system
        let mut B  = DMatrix::<f64>::identity(N, N);

        //Defines the scaling
        let mut D  = DMatrix::<f64>::identity(N, N);
        
        //The covariance matrix (the C in CMA-ES)
        let mut C = &B*&D*((&B*&D).transpose());

        //Initial eigen value as timestep 0 (due to identity initilisations)
        let mut eigenval= 0;

        //Expected value of ||N(0,I)|| = norm(randn(N,1))
        let expectation = (N as f64).sqrt() * (1.0-1.0/(4.0*N as f64) + 1.0/((21.0*(N as f64).powi(2))));
        

        //-----------------optimisation loop-----------------------------
        //In the offspring generation step - compute multiple sets at the same time (although this could overburden the cpu)
        let mut targ_eval = 0;


        //The randomly generated normallly distributed vector
        let mut norm_dist_matrix = DMatrix::<f64>::zeros(N, pop_size);
        
        //The vector that contains the mutated values
        let mut mutation_matrix = DMatrix::<f64>::zeros(N, pop_size);

        //The fitness measurement
        let mut fitnesses  = Vec::<f64>::with_capacity(pop_size);

        //Create the standard normal distribution
        let normal_dist = Normal::new(0.0, 1.0).expect("Failed to create normal distribution");
    

        //Create the rng
        let mut rng =  rand::rng();


        //Simulate the original trajcetory to estimate the best fitness


        let mut best_fitness = self.par_test_trajectory(&mut sim_template, self.trajectory.clone());
        let mut best_x = xmean.clone();



        //Create a debug output file
        let mut db_log = if let Some(db_fp) = debug_fp{
            let db_fp = format!("{}_debug_data.txt", db_fp);

            let mut file = OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .open(db_fp)?;


            file.write_all("iteration,fitness,step_size,sim_gain,sim_padding\n".as_bytes())?;


            Some(file)

        }else{
            None
        };                            




        println!("Optimisation starting....");
        info!("Optimisation starting");

        let mut stale : usize = 0;

        while targ_eval < MAX_EVALS{

            //Pre-calc BD
            let BD = &B * &D;

            //Generate and evaluate offspring=======

            //Generate the normal distributions
            for z in norm_dist_matrix.iter_mut(){
                *z = normal_dist.sample(&mut rng);
            }
            

            //Generate the mutations
            mutation_matrix = &BD * &norm_dist_matrix;
            mutation_matrix *= step_size;
            for mut col in mutation_matrix.column_iter_mut() { col += &xmean; }
            
            
            //Generate and test the trajectories in parallel
            let trajs: Vec<Vec<[f64;3]>> = mutation_matrix.column_iter()
            .map(|c| c.as_slice().chunks_exact(3).map(|p| [p[0],p[1],p[2]]).collect())
            .collect();

            fitnesses  = trajs.into_par_iter()
            .map_init(
                || sim_template.clone(), 
                |sim, traj| self.par_test_trajectory(sim, traj),
            )
            .collect();

            //Sort by fitness (score - lower fitness means less error)        
            //Also sort the indexes - we can cheat this by storing the index of the fitness alongside the fitness

            let mut zipped : Vec<(usize, f64)> = fitnesses.clone().into_iter().enumerate().map(|(i, fitness)| {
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
                targ_eval += 1;
            }           

            if fitnesses[0] < best_fitness{
                best_fitness = fitnesses[0];
                best_x = mutation_matrix.column(indexes[0]).into_owned();
                stale = 0;
            }else{
                info!("Bad mutation: {}", fitnesses[0]);
                stale += 1;
            }

            //Best parent z vectors in order
            let mut selected_z = DMatrix::<f64>::zeros(N, parent_size);
            let mut selected_steps = DMatrix::<f64>::zeros(N, parent_size);

            for (j, &i) in indexes[..parent_size].iter().enumerate() {
                selected_z.set_column(j, &norm_dist_matrix.column(i));
                selected_steps.set_column(j, &(&BD * norm_dist_matrix.column(i)));
            }

            //Compute new weighted mean(s)
            let zmean = &selected_z * &weights;
            xmean = &xmean + step_size *(&BD * &zmean);

            //Update the evolution paths
            step_size_evolution_path = (1.0 - step_size_decay_rate) * &step_size_evolution_path + ((step_size_decay_rate * (2.0-step_size_decay_rate) * eff_selection_size).sqrt()) * (&B*&zmean);
            
            //Determine whether the rank one update decay is included
            let hsig = step_size_evolution_path.norm()/ (1.0 - (1.0 - step_size_decay_rate).powf(2.0*targ_eval as f64/pop_size as f64)).sqrt()/expectation < 1.4+ 2.0/(N as f64 + 1.0);

            let hsig = if hsig{
                1.0
            }else{0.0};

            c_evolution_path = (1.0-r1_decay_rate) * &c_evolution_path + hsig * (r1_decay_rate*(2.0-r1_decay_rate) * eff_selection_size).sqrt() * (&B*&D*&zmean);
          

            //Adapt the covariance matrix
            C = (1.0 - r1_learning_rate - parent_learning_rate) * &C
                + r1_learning_rate
                    * (&c_evolution_path * c_evolution_path.transpose()
                        + (1.0 - hsig) * r1_decay_rate * (2.0 - r1_decay_rate) * &C)
                + parent_learning_rate
                    * &selected_steps
                    * DMatrix::from_diagonal(&weights)
                    * selected_steps.transpose();
                
            //Adapt the step size
            step_size *= ((step_size_decay_rate/step_size_damping) * (step_size_evolution_path.norm()/expectation - 1.0)).exp();


            //Update B and D from C
            if targ_eval as f64 - eigenval as f64 > (pop_size as f64)/(r1_learning_rate + parent_learning_rate)/N as f64/10.0{
                eigenval = targ_eval;
                
                //Enforce symmetry
                C = (&C + C.transpose()) * 0.5;

                //Eigen decomposition to calculate B and D
                let eig = SymmetricEigen::new(C.clone());
                B = eig.eigenvectors;

                //Eigen values clapmed so no NANs appear
                D = DMatrix::from_diagonal(&eig.eigenvalues.map(|x| x.max(1e-20).sqrt()));

            }

            //If there is a debug filepath
            if let Some(debug_fp) = debug_fp{

                let fp = format!("{}_{}.txt", debug_fp, targ_eval);

                //Save the best trajectory
                let mut file = OpenOptions::new()
                .create(true)
                .write(true)
                .truncate(true)
                .open(fp)
                .unwrap();                            

                
                let flat : Vec<f64>= best_x.iter().copied().collect();
                let best_traj : Vec<[f64;3]> = flat.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();

                let mut traj_string : String = String::new();

                for coord in best_traj{
                    let line = format!("({},{},{})\n", coord[0], coord[1], coord[2]);
                    traj_string.push_str(&line);                  
                }

                file.write_all(traj_string.as_bytes())?;


                let db_line = format!("{},{},{},{},{}\n", targ_eval, best_fitness, step_size, sim_gain, sim_padding);
                db_log.as_ref().unwrap().write_all(db_line.as_bytes())?;


            };

            //If target is close enough (quit)
            if best_fitness < TARG_ERR && fidelity_mode >= 2{
                break;
            }

            //Escape flat fitness
            if fitnesses[0] == fitnesses[(0.7*pop_size as f64).ceil() as usize - 1]{
                //Increase the step size
                step_size = step_size * (0.2 + step_size_decay_rate/step_size_damping).exp();
                println!("Warning: flat fitness");
                info!("Flat fitness");
            }

            //If the step size is small than a cell - increase the fidelity of the sim
            if step_size * D.diagonal().max() < CELL_SIZE || stale > 7{


                if fidelity_mode == 0{

                    //Use a smaller step size
                    step_size = 0.5 * INIT_STEP_SIZE;
                    //Increase the fidelity of the sim
                    sim_gain = 0.5;
                    sim_padding = 50;

                    sim_template.set_erosion_gain(sim_gain);
                    sim_template.set_erosion_padding(sim_padding);


                    fidelity_mode = 1;
                }else if fidelity_mode == 1{
                    //Use a smaller step size
                    step_size = 0.25 * INIT_STEP_SIZE;
                    //Increase the fidelity of the sim
                    sim_gain = 0.7;
                    sim_padding = 100;
                    sim_template.set_erosion_gain(sim_gain);
                    sim_template.set_erosion_padding(sim_padding);

                    fidelity_mode = 2
                }else{

                    //Maybe implement increasing the trajectory interpolation?   
                    break;                 
                }

                // Full solver state reset for the new landscape
                C = DMatrix::<f64>::identity(N, N);
                B = DMatrix::<f64>::identity(N, N);
                D = DMatrix::<f64>::identity(N, N);
                c_evolution_path = DVector::<f64>::zeros(N);
                step_size_evolution_path = DVector::<f64>::zeros(N);
                eigenval = targ_eval;

                // Re-score current mean/best under the new fidelity so best_fitness stays valid
                let mean_traj: Vec<[f64; 3]> = xmean
                    .as_slice()
                    .chunks_exact(3)
                    .map(|c| [c[0], c[1], c[2]])
                    .collect();

                best_x = xmean.clone();
                best_fitness = self.par_test_trajectory(&mut sim_template.clone(), mean_traj);
                targ_eval += 1;


                stale = 0;

                info!("Fidelity mode changed to: {}", fidelity_mode);

            }



            //Print the stats
            println!("Evaluation: {} - score: {}", targ_eval, fitnesses[0]);
            info!("Evaluation: {} - score: {}", targ_eval, fitnesses[0]);
        }


        //Print the stats
        println!("BEST: Evaluation: {} - score: {}", targ_eval, best_fitness);
        info!("BEST: Evaluation: {} - score: {}", targ_eval, best_fitness);
        

        //Extract the best trajectory
        //Reconstruct the vector
        let flat : Vec<f64>= best_x.iter().copied().collect();
        let best_traj : Vec<[f64;3]> = flat.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();


        //Return the best generated trajectory
        Ok(best_traj)
    }


}



