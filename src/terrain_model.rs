/*
Main terrain modeller
*/
#![allow(dead_code)]

use std::{fmt::Display, fs::File, io::Write};

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::tool::ToolShape;

use anyhow::bail;

///A simplified terrain model - for topdown cell based modelling we only need a repose angle to model the erosion
pub struct TerrainModel{
    ///The angle of repose in radians (for less computation)
    repose_angle : f32
}

impl TerrainModel{
    pub fn create(repose_angle : f32) -> Self{
        
        Self{
            repose_angle
        }
    }
}


///Determines
#[derive(Clone, PartialEq)]
enum ContactType{
    ///The height of the tool cell
    Tool(f32),
    ///An cell that the tool will follow
    Trajectory,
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
struct ContactMap{
    ///The contact map itself (overlayed onto the terrain map to calculate where the contact occurs)
    map : Vec<Vec<ContactType>>,

    ///Contact map number of cells per row
    map_width : isize,
    ///Contact map number of cells per column
    map_height : isize,

    ///The tool trajectory
    trajectory : Vec<(usize, usize, f32)>,

    tool_shape : ToolShape,

    ///The current position of the tool
    pos_index : usize


}

impl ContactMap{

    pub fn create(map_width : usize, map_height : usize, tool_shape: ToolShape, trajectory : Vec<(f32, f32, f32)>) -> Self{


        //Create the occupancy grid
        let map = vec![vec![ContactType::Empty ; map_width]; map_height];
        

        //Convert the trajectory to a pixel space representation
        let traj = traj_to_pixel(trajectory);

        //Interpolate between the trajectory points to increase the fidelity of the simution
        //let traj = interpolate_traj(traj);


        //Set the tool to the starting index
        let pos_index = 0;


        Self { map, map_width : map_width as isize, map_height : map_height as isize, trajectory: traj, tool_shape, pos_index}
    }

    pub fn tool_bounding_box(&self) -> [[isize;2];2]{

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

        if self.pos_index == self.trajectory.len(){
            return Ok(true)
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

    pub fn curr_depth(&self) -> f32{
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
pub struct TerrainSim{

    ///The heightmap being modelled
    soil_map : Heightmap,

    ///The simplified soil model
    soil_model : TerrainModel,

    ///The contact map that indicates where the tool is and where the trajectory is
    contact_map : ContactMap,


    ///Indicates if there has been a collision
    collision : bool,

    ///Indicates if its the first of a collision set
    first : bool,

    ///The current timestep of the model
    timestep :i32
        
}


impl TerrainSim{
    ///Initialises the simulator
    pub fn initialise(soil_map : Heightmap, current_tool : ToolShape, soil_model : TerrainModel, trajectory : Vec<(f32, f32, f32)>) -> Self{

        //Create the contact map
        let contact_map = ContactMap::create(soil_map.width(), soil_map.height(), current_tool, trajectory);


        Self { soil_map,  soil_model, contact_map, collision : false, first : true, timestep: 0 }
    }


    /*
TODO:
--Trajectory locator
--Tool locator
-- SImulation step implementation
*/


    ///Simulate the given terrain system
    pub fn simulate(&mut self) -> Result<(), anyhow::Error>{


        //Insert the tool into the contact map
        self.contact_map.next_tool_pos(true)?;

        //Do the first step
        self.step()?;
        self.debug_save(&format!("hmap_{}", self.timestep))?;

        //Sim loop until the trajectory is done
        while false == self.contact_map.next_tool_pos(false).unwrap(){
            self.timestep += 1; 
            //Do a sim step
            self.step()?;

            //Save the heightmap 
            self.debug_save(&format!("hmap_{}", self.timestep))?;

        }

        Ok(())
    }

    ///Compute another simulation step
    fn step(&mut self) -> Result<bool, anyhow::Error>{


        self.collision = false;

        //Resolve collisions
        let collision_map = self.resolve_collision()?;

        //If there is a collision
        if self.collision{
            //Compute deformation (resolve the collision)
            self.compute_deformation(&collision_map)?;

            //Soil erosion
            self.compute_erosion();

        }
        

        //If there is no collision assume that the tool is going to be reinserted (logic check is more complex for tool with direction but not reinsertion)
        self.first = !self.collision;

        Ok(!self.collision)
    }


    
    ///Resolve the collision between the tool position and the soil
    fn resolve_collision(&mut self) -> Result<Vec<Vec<f32>>, anyhow::Error>{

        //Get the corners of the bounding box of the tool
        let tool_bbox = self.contact_map.tool_bounding_box();

        //Get the depth of the tool
        let tool_depth = self.contact_map.curr_depth();
        
        let mut collision_map : Vec<Vec<f32>> = vec![vec![0.0; self.soil_map.width()]; self.soil_map.height()];;

        //Check every cell in the terrain within the bounding box of the tool
        for (i, x) in (tool_bbox[0][0]..tool_bbox[0][1]).enumerate(){

            //Ignore out of bounds interactions
            if x < 0 || x > self.soil_map.width() as isize{
                continue
            }

            for (j, y) in (tool_bbox[1][0]..tool_bbox[1][1]).enumerate(){

                //Ignore out of bound interactions
                if y < 0 || y > self.soil_map.height() as isize{
                    continue
                }

                let x = x as usize;
                let y = y as usize;
                
                let tool_cell_depth = tool_depth - self.contact_map.tool_shape.geometery()[i][j];

                let map_cell_depth = self.soil_map.get_cell_height(x , y)?;

                //If the map is higher than the tool
                if map_cell_depth > tool_cell_depth{
                    //Lower it to the depth of the tool
                    self.soil_map.set_cell_height(x, y, tool_cell_depth)?;

                    //Indicate there has been a collision
                    self.collision = true;

                    //Compute how much soil is collided with
                    collision_map[x][y] = map_cell_depth - tool_cell_depth
                }
            }


        }




        Ok(collision_map)

    }

    ///Compute the deformation caused by the collision
    fn compute_deformation(&mut self, collision_map : &Vec<Vec<f32>>) -> Result<(), anyhow::Error>{


        //Calculate the tool 2D direction (if required)
        let displacement_direction ={
            

            //Get the current and previous positions
            let curr_pos = self.contact_map.trajectory[self.contact_map.pos_index];
            let prev_pos = self.contact_map.trajectory[self.contact_map.pos_index - 1];


            ((curr_pos.1 as isize - prev_pos.1 as isize) as f32).atan2((curr_pos.0 as isize - prev_pos.0 as isize) as f32)


        };

        //If required get the centre cell of the tool
        let centre_cell : [usize;2]= {
            
            //Get the bounding box
            let tool_bbox = self.contact_map.tool_bounding_box();


            [((tool_bbox[0][0] + tool_bbox[0][1])/2) as usize, ((tool_bbox[1][0] + tool_bbox[1][1])/2) as usize]

            //todo: need to handle out of bounds tool centres! 

        };

        ;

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
                    let direction = (( y as isize - centre_cell[1] as isize) as f32).atan2((x as isize - centre_cell[0] as isize) as f32);
                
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
                    let [x, y] = [x as isize + (magnitude as f32 * direction.cos()) as isize,y as isize + (magnitude as f32 * direction.sin()) as isize ];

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
                        self.soil_map.set_cell_height(x , y, self.soil_map.get_cell_height(x, y)? + *cell)?;

                        break

                    }
                }



                 }

            }

           
        Ok(())

    }

    ///Compute the erosion between cells 
    /// N.B. This is based on the method presented by W.Kim et als preprint (there is probably a more efficient way to compute)
    /// Idea: check how much material is eroded (moved) and do it until there is none moved?
    fn compute_erosion(&mut self) -> Result<(), anyhow::Error>{

       

        let angle_of_repose = self.soil_model.repose_angle;

        const CELL_SIZE : f32 = 0.001;

        let dist_pushed = if self.first{
            //Magic number (to be tuned?)
            0.001
        }else{
            let curr_pos = self.contact_map.trajectory[self.contact_map.pos_index];
            let prev_pos = self.contact_map.trajectory[self.contact_map.pos_index  - 1];

            (((curr_pos.1 as isize - prev_pos.1 as isize).pow(2) + (curr_pos.0 as isize - prev_pos.0 as isize).pow(2)) as f32).sqrt()

        };

        //k comes from the paper as a twiddly number
        let k = 0.5;
        
        for _ in 0..100{

            //Create a proxy map to make the changes to without modifying the original
            let mut proxy_map = self.soil_map.clone();

            for (x, row) in self.soil_map.cells().iter().enumerate(){

                //Check every surrounding cell
                for (y, cell) in row.iter().enumerate(){

                    //Check that the cell isn't currently being contacted - as no erosion can happen - check that the current cell has data in it
                    if self.contact_map.map[x][y] != ContactType::Empty || self.soil_map.get_cell_height(x,y)?.is_nan(){
                        //If in contact with the tool - cant take soil from it 
                        continue
                    }


                    let mut height_delta = 0.0;                  

                    

                    //Check that the cell is valid (i.e. in bounds and not being collided with)
                    for i in -1..=1{

                        let rel_x  = x as isize + i;
                        //If the cell is out of width bounds
                        if rel_x < 0 || rel_x > self.soil_map.width() as isize - 1{
                            continue
                        } 

                        for j in -1..=1{

                            let rel_y  = y as isize + j;
                            //If the cell is out of height bounds
                            if rel_y < 0 || rel_y > self.soil_map.height() as isize - 1{
                                continue
                            }

                            let rel_x = rel_x as usize;
                            let rel_y = rel_y as usize;

                            //Check if the cell is in contact - or that the cell has data
                            if self.contact_map.map[rel_x][rel_y] != ContactType::Empty || self.soil_map.get_cell_height(rel_x, rel_y)?.is_nan(){
                                //If in contact with the tool - cant take soil from it 
                                continue
                            }

                            //Otherwise check if the angle is steeper than the angle of repose
                           

                            let angle_diff = (self.soil_map.get_cell_height(rel_x, rel_y)? - self.soil_map.get_cell_height(x, y)?).atan2(CELL_SIZE * ((i *i + j*j) as f32).sqrt() as f32);


                            if angle_diff < -angle_of_repose{
                                height_delta += k*dist_pushed*(angle_diff + angle_of_repose);



                            }else if angle_diff > angle_of_repose{

                                height_delta += k*dist_pushed*(angle_diff - angle_of_repose);
                            }                    


                        }
                    }

                    
                    //Take the mean 

                    if height_delta != 0.0{
                        //8 neighbours so scaled down by 8
                        height_delta = (0.125) * height_delta;

                        //Change the proxy map so that future calculations are unchanged (i.e. all updates done at once)
                        proxy_map.set_cell_height(x, y, self.soil_map.get_cell_height(x, y)? + height_delta)?;


                    }

                 
                }

            }

            //Set the soil map to be equal to the proxy map
            self.soil_map = proxy_map;


        }




        Ok(())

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
                        hmap_copy.set_cell_height(x, y, tool_depth - *height);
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


   



}


 ///Convert a world-space trajectory into a pixel trajectory
fn traj_to_pixel(traj : Vec<(f32, f32, f32)>) -> Vec<(usize, usize, f32)>{

    //The transformation is based on the constants used in the heightmap generator
    const X_BASE : usize = 50;
    const Y_BASE : usize = 2550;

    //Sandbed offset 


    let pixel_vec : Vec<(usize, usize, f32)> = traj.iter().filter_map(|(x, y, z)| {
    
        if let Some(x) = (*x as usize).checked_sub(X_BASE){
            if let Some(y) = Y_BASE.checked_sub(*y as usize){
                Some((x, y, *z / 1000.0))
            }else{
                Option::None
            }
        }else{
            Option::None
        }
    }).collect();


    pixel_vec
}


fn interpolate_traj(traj : Vec<(usize, usize, f32)>) -> Vec<(usize, usize, f32)>{


    todo!()
}