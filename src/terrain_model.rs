/*
Main terrain modeller
*/
#![allow(dead_code)]

use std::{fmt::Display, fs::File, io::Write};

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::tool::ToolShape;

use anyhow::bail;

use rayon::prelude::*;


use std::fs::OpenOptions;
use tracing::{info, error};

///A simplified terrain model - for topdown cell based modelling we only need a repose angle to model the erosion
#[derive(Clone)]
pub struct TerrainModel{
    ///The angle of repose in radians (for less computation)
    repose_angle : f64
}

impl TerrainModel{
    pub fn create(repose_angle : f64) -> Self{
        
        Self{
            repose_angle
        }
    }
}


///Determines
#[derive(Clone, PartialEq)]
enum ContactType{
    ///The height of the tool cell
    Tool(f64),
    ///A nothing cell
    Empty
}

impl Display for ContactType{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self{
            //If the tool is there - we want the height relative to the base
            ContactType::Tool(height) =>{
                write!(f, "{}", height)
            }

            //If nothing is there - consider it invalid/empty
            ContactType::Empty =>{
                write!(f, "NAN")
            }

            _ =>{
                todo!()
            }
        }
    }
}

///The map that contains the tool and the trajectory path
#[derive(Clone)]
struct ContactMap{
    ///The contact map itself (overlayed onto the terrain map to calculate where the contact occurs)
    map : Vec<Vec<ContactType>>,

    ///Contact map number of cells per row
    map_width : isize,
    ///Contact map number of cells per column
    map_height : isize,

    ///The tool trajectory
    trajectory : Vec<(usize, usize, f64)>,

    tool_shape : ToolShape,

    ///The current position of the tool
    pos_index : usize,


}


impl ContactMap{

    pub fn create(map_width : usize, map_height : usize, tool_shape: ToolShape, trajectory : Vec<[f64;3]>, inter_steps : Option<isize>) -> Self{


        //Create the occupancy grid
        let map = vec![vec![ContactType::Empty ; map_width]; map_height];
        


        let traj = if !trajectory.is_empty(){

            //Convert the trajectory to a pixel space representation
            let traj = traj_to_pixel(trajectory);
        
            


            //Interpolate between the trajectory points to increase the fidelity of the simution
            let traj = if inter_steps.is_some() && inter_steps.unwrap() != 0{
                interpolate_traj(traj, inter_steps.unwrap())
            }else{
                traj
            };

            traj
            

        }else{
            vec![(0_usize, 0_usize, 0.0_f64)]
        };




        //Set the tool to the starting index
        let pos_index = 0;


        Self { map, map_width : map_width as isize, map_height : map_height as isize, trajectory: traj, tool_shape, pos_index}
    }

    ///Set a new trajectory for the contact map
    pub fn set_trajectory(&mut self, trajectory : Vec<[f64;3]>, interpolation_steps : Option<isize>){

        //Convert the new trajectory to pixels
        let traj = traj_to_pixel(trajectory);

        //Interpolate the trajectory if required
        if let Some(interpolation_steps) = interpolation_steps{
            self.trajectory = interpolate_traj(traj, interpolation_steps);
        }else{
            self.trajectory = traj
        }

        //Reset the trajectory index
        self.pos_index = 0;

    }

    pub fn tool_bounding_box(&self) -> [[isize;2];2]{

         //Calculate the position of the bounding box of the tool (using isize as we don't mind negative here)
         //Calculate the position of the bounding box of the tool (using isize as we don't mind negative here)
        let min_x = self.trajectory[self.pos_index].0 as isize - (self.tool_shape.bbox_width()/2) as isize;
        let min_y = self.trajectory[self.pos_index].1 as isize - (self.tool_shape.bbox_height()/2) as isize;


        [[min_x, min_x + self.tool_shape.bbox_width() as isize], [min_y, min_y + self.tool_shape.bbox_height() as isize]]


    }

   

    ///Increase the tool position index and update the contact map
    /// Returns a bool indicating if the trajectory is complete
    pub fn next_tool_pos(&mut self, first :bool) -> Result<bool, anyhow::Error>{

        //If not the first placement - advance the tool along the trajectory
        if !first{
            self.pos_index += 1;
        }

        //If the final position in the trajectory - clear the map
       if self.pos_index == self.trajectory.len() {
            for row in self.map.iter_mut() { row.fill(ContactType::Empty); }
            return Ok(true);
        }

        //Need to clear the current contact map (get rid of previous)
        for row in self.map.iter_mut(){
            for cell in row.iter_mut(){
                *cell =  ContactType::Empty;
            }
        }


        let [[min_x, _], [min_y, _]] = self.tool_bounding_box();


        //Update the cells in the contact map 
        for (i,x) in (min_x..(min_x + self.tool_shape.bbox_width_isize())).enumerate(){
            //ignore all cells off the map
            if x < 0 || x >= self.map_width{
                continue;
            }

            for (j, y) in (min_y..(min_y + self.tool_shape.bbox_height_isize())).enumerate(){
               //Ignore out of bound cells
               if y < 0 || y >= self.map_height{
                    continue;
                }
                
                let tool_height = self.tool_shape.geometery()[i][j];

                if tool_height.is_nan(){
                     self.map[x as usize][y as usize]= ContactType::Empty 
                }else{
                    self.map[x as usize][y as usize] = ContactType::Tool(tool_height);
                }

                
            }
        }   

    

        Ok(false)

    }

    pub fn curr_depth(&self) -> f64{
        self.trajectory[self.pos_index].2
    }



    ///Save the contact map
    pub fn debug_save(&mut self, fp : &str) -> Result<(), anyhow::Error>{

        //Create a file
        let mut file = File::create(fp.to_owned() + ".txt")?;

         let mut mat_string = String::from("");

        //Iterate thorugh each row
        for row in self.map.iter() {
            let mut row_string = String::new();

            for cell in row {
                row_string.push_str(&format!("{},", cell));
            }

            row_string.push('\n');

            mat_string.push_str(&row_string);
        }

        file.write_all(mat_string.as_bytes())?;

        Ok(())

    }





}

///The terrain simulation
#[derive(Clone)]
pub struct TerrainSim{

    ///The heightmap being modelled
    soil_map : Heightmap,

    ///The simplified soil model
    soil_model : TerrainModel,

    ///The contact map that indicates where the tool is and where the trajectory is
    contact_map : ContactMap,

    ///Indicates if the tool is in contact with the soil
    in_contact : bool,

    ///Indicates if its the first of a collision set
    first : bool,

    ///The current timestep of the model
    timestep :i32,
        

    ///Erosion gain
    erosion_gain : f64,

    ///Erosion padding 
    erosion_padding : isize
}


impl TerrainSim{
    ///Initialises the simulator
    pub fn initialise(soil_map : Heightmap, current_tool : ToolShape, soil_model : TerrainModel, trajectory : Vec<[f64;3]>, inter_steps : Option<isize>) -> Self{

        //Create the contact map
        let contact_map = ContactMap::create(soil_map.width(), soil_map.height(), current_tool, trajectory, inter_steps);


        Self { soil_map,  soil_model, contact_map, in_contact : false, first : true, timestep: 0, erosion_gain : 0.5 , erosion_padding : 100}
    }

    ///Set the erosion gain of the simulation
    pub fn set_erosion_gain(&mut self, new_gain :f64){
         info!("Padding set to {}", new_gain);
        self.erosion_gain = new_gain
    }

    ///Set the erosion padding of the simulation
    pub fn set_erosion_padding(&mut self, new_padding : isize){
        info!("Padding set to {}", new_padding);
        self.erosion_padding = new_padding
    }

    ///Set the soil map (useful when optimising)
    pub fn set_map(&mut self, soil_map : Heightmap){
        self.soil_map = soil_map;
    }

    ///Get the soil map
    pub fn get_map(&self) -> Heightmap{
        self.soil_map.clone()
    }

    //Contact map accessor
    pub fn set_trajectory(&mut self, trajectory : Vec<[f64;3]>, interpolation_steps : Option<isize>){
        self.contact_map.set_trajectory(trajectory, interpolation_steps);
    }



    ///Simulate the given terrain system
    pub fn simulate(&mut self, debug_fp : Option<&str>) -> Result<(), anyhow::Error>{

        //Insert the tool into the contact map
        self.contact_map.next_tool_pos(true)?;

        //Do the first step
        self.step()?;        

        //Sim loop until the trajectory is done
        while false == self.contact_map.next_tool_pos(false)?{
            self.timestep += 1; 
            //Do a sim step
            self.step()?;


            //Only save the heightmap if a filepath is given
            if debug_fp.is_some(){
                 //Save the heightmap 
                self.debug_save(&format!("{}_{}", debug_fp.unwrap(), self.timestep))?;
            }         

        }

        //Do a final erosion step after the tool is removed (step back to avoid going over bounds)
        self.contact_map.pos_index -= 1;
        self.compute_erosion()?;

        Ok(())
    }

    ///Simulate just erosion
    pub fn sim_erosion(&mut self) -> Result<(), anyhow::Error>{

        //Call the function once - as it has it's own internal loop
        self.compute_erosion()

    }


    ///Compute another simulation step
    fn step(&mut self) -> Result<bool, anyhow::Error>{


        let was_in_contact = self.in_contact;
        //Resolve collisions
        let collision_map = self.resolve_collision()?;

   

        if self.in_contact || was_in_contact {
            self.compute_deformation(&collision_map)?;
            self.compute_erosion()?;
        }

        //If there is no collision assume that the tool is going to be reinserted (logic check is more complex for tool with direction but not reinsertion)
        self.first = !self.in_contact;


        Ok(!self.in_contact)
    }


    
    ///Resolve the collision between the tool position and the soil
    fn resolve_collision(&mut self) -> Result<Vec<Vec<f64>>, anyhow::Error>{

        //Get the corners of the bounding box of the tool
        let tool_bbox = self.contact_map.tool_bounding_box();

        //Get the depth of the tool
        let tool_depth = self.contact_map.curr_depth();
        
        let mut collision_map : Vec<Vec<f64>> = vec![vec![0.0; self.soil_map.height()]; self.soil_map.width()];

        let mut in_contact = false;

        //Check every cell in the terrain within the bounding box of the tool
        for (i, x) in (tool_bbox[0][0]..tool_bbox[0][1]).enumerate(){

            //Ignore out of bounds interactions
            if x < 0 || x >= self.soil_map.width() as isize{
                continue
            }

            for (j, y) in (tool_bbox[1][0]..tool_bbox[1][1]).enumerate(){

                //Ignore out of bound interactions
                if y < 0 || y >= self.soil_map.height() as isize{
                    continue
                }

                let x = x as usize;
                let y = y as usize;
                
                let tool_cell_depth = tool_depth - self.contact_map.tool_shape.geometery()[i][j];

                let map_cell_depth = self.soil_map.get_cell_height(x , y)? as f64;

                if map_cell_depth >= tool_cell_depth - 1e-6 {
                    in_contact = true;
                }

                if map_cell_depth >= tool_cell_depth - 1e-6 {
                    in_contact = true;
                }

                //If the map is higher than the tool
                if map_cell_depth > tool_cell_depth{
                    //Lower it to the depth of the tool
                    self.soil_map.set_cell_height(x, y, tool_cell_depth as f32)?;                    

                    //Compute how much soil is collided with
                    collision_map[x][y] = map_cell_depth - tool_cell_depth
                }
                }

            }
        
        self.in_contact = in_contact;





        Ok(collision_map)

    }
    

    ///Compute the deformation caused by the collision
    fn compute_deformation(&mut self, collision_map : &Vec<Vec<f64>>) -> Result<(), anyhow::Error>{


        //Calculate the tool 2D direction (if required)

        let displacement_direction = if !self.first{
            //Get the current and previous positions
            let curr_pos = self.contact_map.trajectory[self.contact_map.pos_index];
            let prev_pos = self.contact_map.trajectory[self.contact_map.pos_index - 1];


            ((curr_pos.1 - prev_pos.1) as f64).atan2((curr_pos.0 as isize - prev_pos.0 as isize) as f64)


        }else{
            0.0
        };

        //If required get the centre cell of the tool
        let centre_cell : [usize;2]= {
            
            //Get the bounding box
            let tool_bbox = self.contact_map.tool_bounding_box();

            [((tool_bbox[0][0] + tool_bbox[0][1])/2) as usize, ((tool_bbox[1][0] + tool_bbox[1][1])/2) as usize]

            //todo: need to handle out of bounds tool centres! 

        };


        //Go through every cell in the collision map
        for (x, row) in collision_map.iter().enumerate(){

            for (y, cell) in row.iter().enumerate(){    
                //Ignore cells with 0 displaced soil
                if *cell == 0.0{
                    continue
                }
                 //If soil has been collided with - determine where it is displaced to

                //*For now assuming no compression of the soil*

                let direction = if self.first{   //Move radially outward if the first of a collision (i.e. insertion)              

                    //Calculate the angle from the centre cell
                    let direction = (( y as isize - centre_cell[1] as isize) as f64).atan2((x as isize - centre_cell[0] as isize) as f64);
                
                    direction


                }else{//Otherwise move in direction of tool                

                    displacement_direction
                };

                

                let mut magnitude : usize = 0;

                //Given the direction of the tool - find the first cell in that direction from the current collision cell that isn't being collided with
                //(Similar to a raycast?)


                loop{
                    //Increase the magnitude of the move vector until it reaches a cell that hasn't been collided with
                    magnitude += 1;

                    //Get the relative cell position
                    let [x, y] = [x as isize + (magnitude as f64 * direction.cos()) as isize,y as isize + (magnitude as f64 * direction.sin()) as isize ];

                    //Check to see if it is outof bounds of the map (so we don't care)
                    if x < 0 || x > self.soil_map.width() as isize - 1{
                        break
                    }

                    if y < 0 || y > self.soil_map.height() as isize - 1{
                        break
                    }

                    //Cast to usize to stop multiple casts
                    let x = x as usize;
                    let y = y as usize;

                    //If there is no collision in the cell
                    if collision_map[x][y] == 0.0{
                        //Displace the sand to it
                        self.soil_map.set_cell_height(x , y, self.soil_map.get_cell_height(x, y)? + *cell as f32)?;

                        break

                    }
                }

                }

            }

           
        Ok(())

    }


    ///Compute the soil erosion due to the angle of repose
    fn compute_erosion(&mut self) -> Result<(), anyhow::Error> {
       
        //Each cell is 1mm
        const CELL: f64 = 0.001;
        
        //Minimum change required to indicate another iteration required
        const EPS: f64 = 1e-7;                       

        //Maximum slope 
        let max_slope: f64 = self.soil_model.repose_angle.tan();
        //Twiddle number from the paper (it's a gain)
        let k = self.erosion_gain;

        //Maximum slopes for orthogonal cells and diagonal cells
        let max_slope_orth = max_slope * CELL;
        let max_slope_diag = max_slope * CELL * std::f64::consts::SQRT_2;

         //Get the number of cells moved
        let dist_pushed = if self.first{
            //Magic number (to be tuned?)
            1.0
        }else{
            let curr_pos = self.contact_map.trajectory[self.contact_map.pos_index];
            let prev_pos = self.contact_map.trajectory[self.contact_map.pos_index  - 1];

            (((curr_pos.1 - prev_pos.1).pow(2) + (curr_pos.0 - prev_pos.0).pow(2)) as f64).sqrt()

        };

        //The number of iterations the erosion calc should do
        let iterations = (dist_pushed.ceil() as usize * 10).clamp(1000,  10000);

        //Get the width and height of the soil map
        let (map_width, map_height) = (self.soil_map.width(), self.soil_map.height());


        //Calculate the region to be eroded - based on previous and current tool location
        //A bounding box that contains the previous and current tool boxes is used to ensure that erosion occurs
        let tool_bounds = self.contact_map.tool_bounding_box();
        

        // Previous box: current box shifted back by the step just taken
        let (mut min_x, mut max_x) = (tool_bounds[0][0], tool_bounds[0][1] -1);
        let (mut min_y, mut max_y) = (tool_bounds[1][0], tool_bounds[1][1] - 1);

        if self.contact_map.pos_index > 0 {
            let curr = self.contact_map.trajectory[self.contact_map.pos_index];
            let prev = self.contact_map.trajectory[self.contact_map.pos_index - 1];
            let dx = prev.0 as isize - curr.0 as isize;
            let dy = prev.1 as isize - curr.1 as isize;

            // Union with the shifted box
            min_x = min_x.min(tool_bounds[0][0] + dx);
            max_x = max_x.max(tool_bounds[0][1] + dx);
            min_y = min_y.min(tool_bounds[1][0] + dy);
            max_y = max_y.max(tool_bounds[1][1] + dy);
        }

        // Then pad and clamp exactly as before
        let (mw, mh) = (map_width as isize, map_height as isize);
        let row_min = (min_x + 1 - self.erosion_padding).clamp(1, mw) as usize;
        let row_max = (max_x + 1 + self.erosion_padding).clamp(1, mw) as usize;
        let col_min = (min_y + 1 - self.erosion_padding).clamp(1, mh) as usize;
        let col_max = (max_y + 1 + self.erosion_padding).clamp(1, mh) as usize;

        // 1-cell padding all round
        let stride = map_height + 2;                          
        let len = (map_width + 2) * stride;

        // One-off copy into flat padded buffers to reduce soil map accesses
        let mut cell_height = vec![0.0_f64; len];
        let mut free_mask = vec![false; len];
        let tool_depth = self.contact_map.curr_depth();
        for x in 0..map_width {
            for y in 0..map_height {
                let v = self.soil_map.get_cell_height(x, y)?;
                let i = (x + 1) * stride + (y + 1);
                if !v.is_nan() {
                    cell_height[i] = v as f64;
                    free_mask[i] = match self.contact_map.map[x][y] {
                            ContactType::Empty => true,
                            ContactType::Tool(h) => {
                                // Tool underside at this cell; free if soil is clearly below it
                                let tool_cell_depth = tool_depth - h;
                                v < tool_cell_depth as f32 - 1e-6
                            }
                        };
                    free_mask[i] = match self.contact_map.map[x][y] {
                            ContactType::Empty => true,
                            ContactType::Tool(h) => {
                                // Tool underside at this cell; free if soil is clearly below it
                                let tool_cell_depth = tool_depth - h;
                                v < tool_cell_depth as f32 - 1e-6
                            }
                        };
                }
            }
        }

        let s = stride as isize;
        // (offset, threshold) - slope mask
        let slope_mask: [(isize, f64); 8] = [
            (-s - 1, max_slope_diag), (-s, max_slope_orth), (-s + 1, max_slope_diag),
            (-1, max_slope_orth),                     (1, max_slope_orth),
            (s - 1, max_slope_diag),  (s, max_slope_orth),  (s + 1, max_slope_diag),
        ];

        //Total change
        let mut delta = vec![0.0_f64; len];

        //Erosion iteration
        for _ in 0..iterations {

            //Calculate the deltas (using rayons parlallelism - and an isolated area to calculate over)
            let max_delta =delta[row_min * stride..(row_max + 1) * stride]
                                .par_chunks_mut(stride)
                                .enumerate()
                                .map(|(r, out)| {
                    let row = r + row_min;
                    let mut local_max = 0.0_f64;
                  
                    for col in col_min..=col_max {
                        //Get the position in the flat buffer
                        let i = row * stride + col;
                        out[col] = 0.0;
                        //If the cell is not free (i.e. in contact with the tool)
                        if !free_mask[i] { continue; }
                        
                        //Current height
                        let curr_height = cell_height[i];

                        let mut sum = 0.0_f64;
                        
                        
                        for &(offset, threshold) in &slope_mask {
                            let n = (i as isize + offset) as usize;
                            if !free_mask[n] { continue; }
                            let height_delta = cell_height[n] - curr_height;
                            
                            let excess = height_delta.abs() - threshold;
                            if excess > EPS {
                                sum += k * excess * height_delta.signum();
                            }
                        }

                        let d = sum * 0.125;
                        out[col] = d;
                        local_max = local_max.max(d.abs());
                    }
                    local_max
                })
                .reduce(|| 0.0, f64::max);

            //Settled
            if max_delta < EPS { break; }

            cell_height
            .par_chunks_mut(stride)
            .zip(delta.par_chunks(stride))
            .enumerate()
            .for_each(|(row, (h, d))| {
                if row < row_min || row > row_max {return;}
                for col in col_min..=col_max {h[col] += d[col]; }
            });
        }

        // Write back once -- only need to write to cells that are around the tool that could potentially erode
        for row in row_min..=row_max {
                for col in col_min..=col_max {
                    let i = row * stride + col;
                    if free_mask[i] {
                        self.soil_map.set_cell_height(row - 1, col - 1, cell_height[i] as f32)?;
                    }
                }
            }

        Ok(())
    }


    ///Save the heightmap model - no tool involved
    pub fn save_model_map(&mut self, fp : &str) -> Result<(), anyhow::Error>{

        self.soil_map.save_to_file(fp)

    }


    //Save the projection of the tool ontop of the heightmap
    fn debug_save(&mut self, fp : &str) -> Result<(), anyhow::Error>{

        //First create a copy of the current heightmap
        let mut hmap_copy = self.soil_map.clone();

         //Get the depth of the tool
        let tool_depth = self.contact_map.curr_depth();

        //Put the contact map on the heightmap as an overlay
        for (x, row) in (&self.contact_map.map).iter().enumerate(){
            for (y, pnt) in row.into_iter().enumerate(){
                
                match pnt{
                    ContactType::Tool(height) => {

                        //'move' the tool to the height
                        hmap_copy.set_cell_height(x, y, (tool_depth - *height) as f32);
                    }

                    //Otherwise do nothing
                    _ => {}
                }
                
            }
        }


        //Save the heightmap
        hmap_copy.save_to_file(fp);


        Ok(())
    }


    ///Reset the simulation
    pub fn reset(&mut self, trajectory : Vec<[f64;3]>, interpolation_steps : Option<isize>, soil_map : Heightmap){

        self.contact_map.set_trajectory(trajectory, interpolation_steps);
        self.contact_map.pos_index = 0;

        self.soil_map = soil_map;

        self.in_contact = false;

        self.first = true;

        self.timestep = 0;

    }


}


 ///Convert a world-space trajectory into a pixel trajectory
fn traj_to_pixel(traj : Vec<[f64;3]>) -> Vec<(usize, usize, f64)>{

    //The transformation is based on the constants used in the heightmap generator
    const X_BASE : isize = -75;
    const Y_BASE : isize = 2600;

    //Sandbed offset 


    let pixel_vec : Vec<(isize, isize, f64)> = traj.iter().filter_map(|[x, y, z]| {

       
    
        if let Some(x) = (*x as isize).checked_sub(X_BASE){

            if let Some(y) = Y_BASE.checked_sub(*y as isize){
                Some((x, y, *z / 1000.0))

            }else{
                Option::None
            }
        }else{
            Option::None
        }
    }).collect();

    let pixel_vec= pixel_vec.iter().map(|(x, y, z)|{
        (*x as usize, *y as usize, *z)
    }).collect();


    pixel_vec
}


///Interpolate between trajectory points to add some more continuity to the simulation
fn interpolate_traj(traj : Vec<(usize, usize, f64)>, steps_between : isize) -> Vec<(usize, usize, f64)>{


    //Strategy 
    //-Calculate euclidean distance between trajectory points and also direction
    //Take x number of steps along that distance (based on the step size)
    //At each step log that position as a trajectory position


    let last = traj.last().unwrap();


    let mut interpolated_traj : Vec<(usize, usize, f64)> = vec![];


    //For every position in the trajectory
    for i in 0..(traj.len() - 1){

        //Current pos
        let curr_pos =  traj[i];

        //Next pos
        let next_pos = traj[i+1];


        //Calculate the distance between each point in the respective axis
        let x_dist = (next_pos.0 - curr_pos.0) as isize ;
        let y_dist = (next_pos.1  - curr_pos.1) as isize ;
        let z_dist = next_pos.2 - curr_pos.2;


        //Calculate the size of each step for each axis

        let x_step = x_dist/(steps_between + 1);
        let y_step = y_dist/(steps_between + 1);
        let z_step = z_dist/(steps_between as f64 + 1.0);

        for j in 0..=steps_between{

            let new_x = curr_pos.0  as isize + x_step*j;
            let new_y = curr_pos.1 as isize + y_step*j;
            let new_z = curr_pos.2 + z_step * j as f64;

            interpolated_traj.push((new_x as usize, new_y as usize, new_z))
        }


    }

    //Remembering to put the last point in the trajectory in the trajectory
    interpolated_traj.push(*last);

    //println!("traj: {:?}", interpolated_traj);
    //println!("interpolated trajectory length: {}", interpolated_traj.len());


    const DEBUG : bool = false;

    //Save the interpolated trajectory to a text file
    if DEBUG{

        let fp = "data/interpolated_traj.txt";

        let mut file = File::create_new(fp).expect("Failed to create file");

        let mut file_string = String::new();
    

        for coord in &interpolated_traj{

            file_string.push_str(&format!("({},{},{})\n", coord.0, coord.1, coord.2));
        }

        file.write_all(file_string.as_bytes());

    }

    interpolated_traj

}