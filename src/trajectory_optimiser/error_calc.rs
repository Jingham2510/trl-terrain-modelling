///Different methods to calculate the error of a subbed heightmap

use rustgeomapping::data_types::heightmap::Heightmap;


///Calculate the error by summing every cell
pub fn summed_error(error_map : Heightmap) -> f64{
    let sum : f32 =  error_map.get_flattened_cells().unwrap().into_iter().sum();
    sum as f64
}

///Calculate the error by taking the mean error of every cell
pub fn mean_error(error_map : Heightmap) -> f64{
    
    let count = error_map.no_of_cells();

    let sum : f32 = error_map.get_flattened_cells().unwrap().into_iter().sum();

    return sum as f64/(count  as f64)
    
}

///Calculates the euclidean (l2) norm error
pub fn l2_norm(error_map : Heightmap) -> f64{

    //Square every single cell value
    let squared_map  = error_map.get_flattened_cells().unwrap().into_iter().map(|x| x.powi(2));

    let mut squared_sum :f32 = 0.0;

    for val in squared_map{
        if !val.is_nan(){
            squared_sum += val ;
        }
    }

    //Square root
    squared_sum.sqrt() as f64
}

///Calculates the absolute (l1) norm error
pub fn l1_norm(error_map : Heightmap) -> f64{
    todo!()
}

///Calculates the maximum (l infinity) norm error
pub fn linf_norm(error_map : Heightmap) -> f64{

    error_map.get_flattened_cells().unwrap().into_iter().reduce(f32::max).unwrap_or(0.0) as f64

}