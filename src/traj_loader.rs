///A collection of functions used to load and sample a completed trajectory
 
use polars::prelude::*;
use anyhow::Error;
use std::iter::zip;


//Load a datafile into a trajectory list
pub fn load_trajectory(fp : &str) -> Result<Vec<[f64;3]>, anyhow::Error>{
    
    //Load the data into a dataframe
    let q = LazyCsvReader::new(PlRefPath::new(fp))
            .with_has_header(true)
            .finish()?.collect()?;


    let mut traj : Vec<[f64;3]> = vec![];

    //Extract the position info columns
    let [xs, ys, zs] : [Vec<f64>;3] = [q.column("pos_x")?.f64()?.into_no_null_iter().collect(),
                                                                    q.column("pos_y")?.f64()?.into_no_null_iter().collect(),
                                                                    q.column("pos_y")?.f64()?.into_no_null_iter().collect()];

    for (i, val) in xs.iter().enumerate(){
        traj.push([*val, ys[i], zs[i]])
    }

   Ok(traj)
}



//Sample a given trajectory list
pub fn sample_trajectory(traj : Vec<[f64;3]>, sample_rate : usize) -> Vec<[f64; 3]>{  
    traj.into_iter().step_by(sample_rate).collect()
}




