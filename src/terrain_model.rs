/*
Main terrain modeller
*/

use rustgeomapping::data_types::heightmap::Heightmap;

use crate::tool::ToolShape;


///A simplified terrain model - for topdown cell based modelling we only need a repose angle to model the erosion
struct TerrainModel{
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


///The terrain simulation
pub struct TerrainSim{

    ///The heightmap being modelled
    current_map : Heightmap,
    
    ///The tool doing the manipulation
    current_tool : ToolShape,

    ///The simplified soil model
    soil_model : TerrainModel,

    ///The current position of the tool
    tool_pos : [usize; 2],

    ///The current timestep of the model
    timestep :i32
        
}


impl TerrainSim{
    ///Initialise the simulator
    pub fn initialise(current_map : Heightmap, current_tool : ToolShape, soil_model : TerrainModel, tool_pos : [usize;2]) -> Self{

        Self { current_map, current_tool, soil_model, tool_pos, timestep: 0 }

    }

}

/*
TODO:
--Trajectory locator
--Tool locator
-- SImulation step implementation
*/