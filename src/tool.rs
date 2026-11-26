/* 
Contains the information regarding a tool - represented by a cellmap
The 2.5D representation is limited by the fact it cannot represent concave shapes
NOTE: Each tool cell should represent 1mm^2
*/


use anyhow::Error;
use std::fs::{File,read};
use std::io::{BufRead, BufReader};


///A ToolShape represents the outline of a tool used to manipulate soil
/// It is represented by a matrix that forms a bounding box
/// and filled cells that indicate the distance the geoemetry is from the lowest cell (i.e. the depth of the tool)
#[derive(Clone)]
pub struct ToolShape{

    ///The cells representing the geometery of the tool
    geometery : Vec<Vec<f64>>,

    ///Tool bounding box width
    bbox_width : usize,
    ///Tool bounding box height
    bbox_height : usize
}


impl ToolShape{


    ///Non-existant tool
    pub fn no_tool() -> Self{
        Self { geometery: vec![], bbox_width: 0, bbox_height: 0 }
    }

    ///Load a tool from a filepath (similar to the heightmap loading operation)
    pub fn load_tool(tool_fp : &str) -> Result<Self, anyhow::Error>{

        //Open the file
        let tool_file = File::open(tool_fp)?;

        //Go through each line and load the file as a matrix
        let line_reader = BufReader::new(tool_file);

        let mut geometery : Vec<Vec<f64>> = vec![];
        let mut bbox_height: usize = 0;
        let mut bbox_width: usize = 0;
        let mut width_set = false;

         //Go through each cell and update the
        for line in line_reader.lines() {
            //Create the empty row
            let mut row: Vec<f64> = vec![];

            //Split via comma then iterate
            for token in line?.split(",") {
                if !token.is_empty() {
                    if !width_set {
                        bbox_width += 1;
                    }

                    if token == "X"{
                        row.push(f64::NAN);
                        continue
                    }

                    row.push(token.parse::<f64>()?);
                }
            }

            if !width_set {
                width_set = true;
            }

            //Store the row
            geometery.push(row);
            bbox_height += 1;
        }

        Ok(Self{
            geometery,
            bbox_height,
            bbox_width
        })
    }


    pub fn geometery(&self) -> &Vec<Vec<f64>>{
       return &self.geometery
    }

    pub fn bbox_height(&self) -> usize{
        self.bbox_height
    }

    pub fn bbox_width(&self) -> usize{
        self.bbox_width
    }


    pub fn bbox_height_isize(&self) -> isize{
        self.bbox_height as isize
    }

    pub fn bbox_width_isize(&self) -> isize{
        self.bbox_width as isize
    }



}