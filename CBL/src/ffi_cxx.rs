#![allow(unused_imports)]

use std::ffi::c_void;
use std::os::raw::{c_char, c_int};
use std::ptr;
use crate::kmer::{IntKmer, Kmer, Base};
use crate::CBL;
use std::ffi::CStr;
use std::path::Path;

const K: usize = 15;

type MyCBL = CBL<K, u64, 14>;

#[repr(C)]
pub struct BoolVec {
    pub ptr: *mut bool,
    pub len: usize,
}

#[no_mangle]
pub extern "C" fn initCBL() -> *mut c_void {
    let instance = MyCBL::new(); 
    Box::into_raw(Box::new(instance)) as *mut c_void
}

#[no_mangle]
pub extern "C" fn deleteCBL(ptr: *mut c_void) {
    if !ptr.is_null() {
        unsafe { drop(Box::from_raw(ptr as *mut MyCBL)) };
    }
}

#[no_mangle]
pub extern "C" fn insert_kmer(ptr: *mut c_void, seq: *const u8, len: usize) -> bool {
    if ptr.is_null() || seq.is_null() || len != K {
        return false;
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    let mut value: u64 = 0;
    for &b in slice {
        match u64::from_nuc(&b) {
            Some(bits) => {
                value <<= 2;
                value |= bits;
            }
            None => return false, 
        }
    }

    let kmer = IntKmer::<K, u64>::from_int(value);
    cbl.insert(kmer)
}

#[no_mangle]
pub extern "C" fn insert_seq(ptr: *mut c_void, seq: *const u8, len: usize) {
    if ptr.is_null() || seq.is_null() || len < K {
        return;
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    cbl.insert_seq(slice);
}

#[no_mangle]
pub extern "C" fn remove_kmer(ptr: *mut c_void, seq: *const u8, len: usize) -> bool {
    use crate::kmer::{IntKmer, Kmer, Base};

    if ptr.is_null() || seq.is_null() || len != K {
        return false;
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    let mut value: u64 = 0;
    for &b in slice {
        match u64::from_nuc(&b) {
            Some(bits) => {
                value <<= 2;
                value |= bits;
            }
            None => return false, // invalid base
        }
    }

    let kmer = IntKmer::<K, u64>::from_int(value);
    cbl.remove(kmer)
}

#[no_mangle]
pub extern "C" fn remove_seq(ptr: *mut c_void, seq: *const u8, len: usize) {
    if ptr.is_null() || seq.is_null() || len < K {
        return;
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    cbl.remove_seq(slice);
}

#[no_mangle]
pub extern "C" fn contains_kmer(ptr: *const c_void, seq: *const u8, len: usize) -> bool {

    if ptr.is_null() || seq.is_null() || len != K {
        return false;
    }

    let cbl = unsafe { &*(ptr as *const MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    let mut value: u64 = 0;
    for &b in slice {
        match u64::from_nuc(&b) {
            Some(bits) => {
                value <<= 2;
                value |= bits;
            }
            None => return false, // invalid base
        }
    }

    let kmer = IntKmer::<K, u64>::from_int(value);
    cbl.contains(kmer)
}

#[no_mangle]
pub extern "C" fn contains_all(ptr: *const c_void, seq: *const u8, len: usize) -> bool {
    if ptr.is_null() || seq.is_null() || len < K {
        return false;
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    cbl.contains_all(slice)
}

#[no_mangle]
pub extern "C" fn contains_seq(ptr: *const c_void, seq: *const u8, len: usize) -> BoolVec {
    if ptr.is_null() || seq.is_null() || len < K {
        return BoolVec { ptr: std::ptr::null_mut(), len: 0 };
    }

    let cbl = unsafe { &mut *(ptr as *mut MyCBL) };
    let slice = unsafe { std::slice::from_raw_parts(seq, len) };

    let mut vec = cbl.contains_seq(slice);
    let result = BoolVec {
        ptr: vec.as_mut_ptr(),
        len: vec.len(),
    };
    std::mem::forget(vec); 
    result
}

#[no_mangle]
pub extern "C" fn kmer_count(ptr: *const c_void) -> usize {
    if ptr.is_null() {
        return 0;
    }

    let cbl = unsafe { &*(ptr as *const MyCBL) };
    cbl.count()
}

#[no_mangle]
pub extern "C" fn is_empty(ptr: *const c_void) -> bool {
    if ptr.is_null() {
        return true;
    }

    let cbl = unsafe { &*(ptr as *const MyCBL) };
    cbl.is_empty()
}

#[no_mangle]
pub extern "C" fn is_canonical(ptr: *const c_void) -> bool {
    if ptr.is_null() {
        return false;
    }

    let cbl = unsafe { &*(ptr as *const MyCBL) };
    cbl.is_canonical()
}

#[no_mangle]
pub extern "C" fn free_bool_vec(vec: BoolVec) {
    if vec.ptr.is_null() {
        return;
    }
    unsafe {
        let _ = Vec::from_raw_parts(vec.ptr, vec.len, vec.len);
    }
}

#[no_mangle]
pub extern "C" fn mergeCBL(cbls: *mut *mut c_void, len: usize) -> *mut c_void {
    if cbls.is_null() || len == 0 {
        return std::ptr::null_mut();
    }

    let raw_slice = unsafe { std::slice::from_raw_parts_mut(cbls, len) };
    let mut_refs: Vec<&mut MyCBL> = raw_slice
        .iter_mut()
        .filter_map(|&mut ptr| {
            if ptr.is_null() {
                None
            } else {
                Some(unsafe { &mut *(ptr as *mut MyCBL) })
            }
        })
        .collect();

    if mut_refs.len() != len {
        return std::ptr::null_mut(); // invalid pointer
    }

    let merged = MyCBL::merge(mut_refs);
    Box::into_raw(Box::new(merged)) as *mut c_void
}

#[no_mangle]
pub extern "C" fn intersectCBL(cbls: *mut *mut c_void, len: usize) -> *mut c_void {
    if cbls.is_null() || len == 0 {
        return std::ptr::null_mut();
    }

    let raw_slice = unsafe { std::slice::from_raw_parts_mut(cbls, len) };
    let mut_refs: Vec<&mut MyCBL> = raw_slice
        .iter_mut()
        .filter_map(|&mut ptr| {
            if ptr.is_null() {
                None
            } else {
                Some(unsafe { &mut *(ptr as *mut MyCBL) })
            }
        })
        .collect();

    if mut_refs.len() != len {
        return std::ptr::null_mut(); // invalid pointer
    }

    let intersected = MyCBL::intersect(mut_refs);
    Box::into_raw(Box::new(intersected)) as *mut c_void
}

#[no_mangle]
pub extern "C" fn save_to_file(ptr: *const c_void, path: *const c_char) {
    

    if ptr.is_null() || path.is_null() {
        return;
    }

    let cbl = unsafe { &*(ptr as *const MyCBL) };
    let c_path = unsafe { CStr::from_ptr(path) };

    if let Ok(str_path) = c_path.to_str() {
        cbl.save_to_file(Path::new(str_path));
    }
}

#[no_mangle]
pub extern "C" fn load_from_file(path: *const c_char) -> *mut c_void {


    if path.is_null() {
        return std::ptr::null_mut();
    }

    let c_path = unsafe { CStr::from_ptr(path) };

    if let Ok(str_path) = c_path.to_str() {
        let cbl = MyCBL::load_from_file(Path::new(str_path));
        return Box::into_raw(Box::new(cbl)) as *mut c_void;
    }

    std::ptr::null_mut()
}

