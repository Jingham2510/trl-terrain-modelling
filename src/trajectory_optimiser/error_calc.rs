///Different methods to calculate the error of a subbed heightmap

use rustgeomapping::data_types::heightmap::Heightmap;


///Calculate the error by summing every cell
pub fn summed_error(error_map : Heightmap) -> f32{
    error_map.get_flattened_cells().unwrap().into_iter().sum()
}

///Calculate the error by taking the mean error of every cell
pub fn mean_error(error_map : Heightmap) -> f32{
    
    let count = error_map.no_of_cells();

    let sum : f32 = error_map.get_flattened_cells().unwrap().into_iter().sum();

    return sum/(count  as f32)
    
}

///Calculates the euclidean (l2) norm error
pub fn l2_norm(error_map : Heightmap) -> f32{

    //Square every single cell value
    let squared_sum : f32 = error_map.get_flattened_cells().unwrap().into_iter().map(|x| x.powi(2)).sum();

    //Square root
    squared_sum.sqrt()

}

///Calculates the absolute (l1) norm error
pub fn l1_norm(error_map : Heightmap) -> f32{
    todo!()
}

///Calculates the maximum (l infinity) norm error
pub fn linf_norm(error_map : Heightmap) -> f32{
    
    error_map.get_flattened_cells().unwrap().into_iter().max().expect("Failed to get max")

}