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
    ///The angle of repose in degrees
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
#[derive(Clone)]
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


        //Calculate the position of the bounding box of the tool (using isize as we don't mind negative here)
        let min_x = self.trajectory[self.pos_index].0 as isize - (self.tool_shape.bbox_width()/2) as isize;
        let min_y = self.trajectory[self.pos_index].1 as isize - (self.tool_shape.bbox_height()/2) as isize;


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


    ///The current timestep of the model
    timestep :i32
        
}


impl TerrainSim{
    ///Initialises the simulator
    pub fn initialise(soil_map : Heightmap, current_tool : ToolShape, soil_model : TerrainModel, trajectory : Vec<(f32, f32, f32)>) -> Self{

        //Create the contact map
        let contact_map = ContactMap::create(soil_map.width(), soil_map.height(), current_tool, trajectory);


        Self { soil_map,  soil_model, contact_map, timestep: 0 }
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
        //self.step()?;



        //Sim loop until the trajectory is done
        while false == self.contact_map.next_tool_pos(false).unwrap(){
            self.timestep += 1; 
            //Do a sim step
            //self.step()?;

            //Save the heightmap 
            self.debug_save(&format!("hmap_{}", self.timestep))?;

        }

        Ok(())
    }

    ///Compute another simulation step
    fn step(&mut self) -> Result<(), anyhow::Error>{

        //Resolve collisions


        //Compute deformation

        //Resolve deformation




        todo!()
    }



    //Save the projection of the tool ontop of the heightmap
    fn debug_save(&mut self, fp : &str) -> Result<(), anyhow::Error>{

        //First create a copy of the current heightmap
        let mut hmap_copy = self.soil_map.clone();

        //Put the contact map on the heightmap as an overlay
        for (x, row) in (&self.contact_map.map).iter().enumerate(){
            for (y, pnt) in row.into_iter().enumerate(){
                
                match pnt{
                    ContactType::Tool(height) => {



                        hmap_copy.set_cell_height(x, y, *height);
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

    println!("{:?}", traj);

    let pixel_vec : Vec<(usize, usize, f32)> = traj.iter().filter_map(|(x, y, z)| {
    
        if let Some(x) = (*x as usize).checked_sub(X_BASE){
            if let Some(y) = Y_BASE.checked_sub(*y as usize){
                Some((x, y, *z))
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