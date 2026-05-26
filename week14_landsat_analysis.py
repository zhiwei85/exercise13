"""
Week 14: GEE Advanced — Landsat Long-Term Trends & Resilience Analysis
Course: NTU Remote Sensing & Spatial Information Analysis
Instructor: Prof. Su Wen-Ray

This script provides utilities for multi-decadal Landsat analysis (2000-2026).
Key components:
- Landsat band harmonization across missions (L5, L7, L8, L9)
- Cloud masking with QA_PIXEL
- Index computation (NDVI, MNDWI, NBR)
- Linear trend analysis
- Resilience metrics
"""

import ee
import geemap
# ============================================================================
# STEP 1: GEE Initialization
# ============================================================================

def initialize_gee(project_id=None):
    """Initialize GEE.

    Pass your real Google Cloud project ID if your account requires one.
    Leave it blank to use the default authenticated Earth Engine project.
    """
    try:
        if project_id and project_id != 'your-project-id':
            ee.Initialize(project=project_id)
        else:
            ee.Initialize()
        print("✓ GEE initialized successfully")
        return True
    except Exception as e:
        print(f"✗ GEE initialization failed: {e}")
        print("Run ee.Authenticate() once, then retry initialize_gee().")
        print("If your class gave you a Google Cloud project ID, call initialize_gee('your-real-project-id').")
        return False


def verify_gee_connection(test_point_lon=121.5, test_point_lat=24.1):
    """Quick GEE connectivity test using SRTM elevation data."""
    try:
        point = ee.Geometry.Point([test_point_lon, test_point_lat])
        elev = ee.Image('USGS/SRTMGL1_003').sample(point, 30).first().get('elevation').getInfo()
        print(f"✓ GEE connected — elevation at ({test_point_lon}, {test_point_lat}): {elev} m")
        return True
    except Exception as e:
        print(f"✗ GEE connectivity test failed: {e}")
        return False


# ============================================================================
# STEP 2: Landsat Band Harmonization
# ============================================================================

def harmonize_landsat_bands(image):
    """
    Harmonize Landsat bands to a common naming convention.
    
    Input: Landsat image with original band names (SR_B1, SR_B2, etc.)
    Output: scaled surface reflectance image with standardized band names
    (Blue, Green, Red, NIR, SWIR1, SWIR2)
    
    Landsat 5 TM:   B1=Blue, B2=Green, B3=Red, B4=NIR, B5=SWIR1, B7=SWIR2
    Landsat 7 ETM+: B1=Blue, B2=Green, B3=Red, B4=NIR, B5=SWIR1, B7=SWIR2
    Landsat 8 OLI:  B2=Blue, B3=Green, B4=Red, B5=NIR, B6=SWIR1, B7=SWIR2
    Landsat 9 OLI-2: B2=Blue, B3=Green, B4=Red, B5=NIR, B6=SWIR1, B7=SWIR2
    """
    
    # Define band selections based on satellite
    # L5 and L7 use bands 1-7, L8 and L9 use bands 2-7
    l5_l7_bands = ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7']
    l8_l9_bands = ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7']
    
    standard_names = ['Blue', 'Green', 'Red', 'NIR', 'SWIR1', 'SWIR2']
    
    spacecraft = ee.String(image.get('SPACECRAFT_ID'))
    is_l5_l7 = ee.List(['LANDSAT_5', 'LANDSAT_7']).contains(spacecraft)

    selected = ee.Image(ee.Algorithms.If(
        is_l5_l7,
        image.select(l5_l7_bands, standard_names),
        image.select(l8_l9_bands, standard_names)
    ))

    # Landsat Collection 2 Level-2 SR scale factor and offset.
    scaled = selected.multiply(0.0000275).add(-0.2)
    return scaled.copyProperties(image, image.propertyNames())


def harmonize_landsat_collection(collection):
    """
    Apply band harmonization to entire Landsat collection.
    
    Args:
        collection: ee.ImageCollection of Landsat images
    
    Returns:
        Harmonized collection with standardized band names
    """
    return collection.map(harmonize_landsat_bands)


# ============================================================================
# STEP 3: Cloud Masking
# ============================================================================

def mask_landsat_clouds(image):
    """
    Mask clouds and cloud shadows in Landsat images using QA_PIXEL band.
    
    QA_PIXEL bit positions:
    - Bit 3: Cloud
    - Bit 4: Cloud shadow
    - Bit 5: Snow/ice
    
    We mask out pixels where bit 3 OR bit 4 are set (i.e., cloud or shadow present).
    """
    qa = image.select('QA_PIXEL')
    
    # Create masks for clear sky (bit NOT set)
    # Bit 3 = cloud (clear if 0)
    # Bit 4 = cloud shadow (clear if 0)
    cloud_mask = qa.bitwiseAnd(1 << 3).eq(0)
    shadow_mask = qa.bitwiseAnd(1 << 4).eq(0)
    
    # Combine masks: both conditions must be true
    clear_mask = cloud_mask.And(shadow_mask)
    
    # Apply mask to all bands except QA_PIXEL
    return image.updateMask(clear_mask)


def mask_landsat_collection(collection):
    """Apply cloud masking to entire Landsat collection."""
    return collection.map(mask_landsat_clouds)


def apply_landsat_l7_slc_mitigation(collection):
    """
    Mitigate Landsat 7 SLC-off gaps (post-May 2003).
    
    After the SLC failure, L7 images have wedge-shaped gaps. This function:
    1. Flags L7 images as potentially affected if they're after May 2003
    2. Allows compositing to fill gaps with other images
    
    Note: GEE's median and mode reducers automatically handle SLC-off gaps
    when compositing multiple images.
    """
    def add_slc_flag(image):
        year = ee.Date(image.get('system:time_start')).get('year')
        spacecraft = ee.String(image.get('SPACECRAFT_ID'))
        
        # L7 images after 2003 are flagged (slc_flag=1)
        slc_flag = ee.Algorithms.If(
            ee.Algorithms.And(
                spacecraft.match('LANDSAT_7'),
                ee.Number(year).gte(2003)
            ),
            1,  # SLC-off affected
            0   # Not affected
        )
        
        return image.set('slc_off_affected', slc_flag)
    
    return collection.map(add_slc_flag)


# ============================================================================
# STEP 4: Spectral Index Computation
# ============================================================================

def add_ndvi(image):
    """
    Compute NDVI (Normalized Difference Vegetation Index).
    
    NDVI = (NIR - Red) / (NIR + Red)
    Range: -1 to 1
    - NDVI > 0.4: Dense vegetation
    - 0.2-0.4: Moderate vegetation
    - 0-0.2: Sparse vegetation
    - < 0: Non-vegetation (water, bare soil)
    """
    ndvi = image.normalizedDifference(['NIR', 'Red']).rename('NDVI')
    return image.addBands(ndvi)


def add_mndwi(image):
    """
    Compute MNDWI (Modified Normalized Difference Water Index).
    
    MNDWI = (Green - SWIR1) / (Green + SWIR1)
    Range: -1 to 1
    - MNDWI > 0.1: Water (ponds, lakes, rivers)
    - -0.1 to 0.1: Mixed/transition
    - < -0.1: Land (soil, vegetation, urban)
    
    Best for detecting water bodies and tracking pond disappearance.
    """
    mndwi = image.normalizedDifference(['Green', 'SWIR1']).rename('MNDWI')
    return image.addBands(mndwi)


def add_nbr(image):
    """
    Compute NBR (Normalized Burn Ratio).
    
    NBR = (NIR - SWIR2) / (NIR + SWIR2)
    Range: -1 to 1
    - NBR > 0.1: Unburned/healthy vegetation
    - 0 to 0.1: Low burn severity
    - -0.1 to 0: Moderate burn severity
    - < -0.1: High burn severity
    
    Used for assessing burn scars and disturbance.
    """
    nbr = image.normalizedDifference(['NIR', 'SWIR2']).rename('NBR')
    return image.addBands(nbr)


def add_all_indices(image):
    """Compute all indices (NDVI, MNDWI, NBR) for an image."""
    image = add_ndvi(image)
    image = add_mndwi(image)
    image = add_nbr(image)
    return image


# ============================================================================
# STEP 5: Load and Preprocess Landsat Collections
# ============================================================================

def load_landsat_collection(start_date, end_date, roi_geometry, cloud_threshold=20):
    """
    Load and preprocess merged Landsat collection (L5, L7, L8, L9).
    
    Args:
        start_date: Start date (YYYY-MM-DD)
        end_date: End date (YYYY-MM-DD)
        roi_geometry: ee.Geometry of region of interest
        cloud_threshold: Maximum cloud cover percentage (0-100)
    
    Returns:
        Preprocessed, harmonized, masked Landsat collection
    """
    
    # Load individual Landsat collections
    l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
    l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
    l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
    
    # Filter by date and ROI
    l5_filtered = l5.filterDate(start_date, end_date).filterBounds(roi_geometry).filter(
        ee.Filter.lt('CLOUD_COVER', cloud_threshold)
    )
    l7_filtered = l7.filterDate(start_date, end_date).filterBounds(roi_geometry).filter(
        ee.Filter.lt('CLOUD_COVER', cloud_threshold)
    )
    l8_filtered = l8.filterDate(start_date, end_date).filterBounds(roi_geometry).filter(
        ee.Filter.lt('CLOUD_COVER', cloud_threshold)
    )
    l9_filtered = l9.filterDate(start_date, end_date).filterBounds(roi_geometry).filter(
        ee.Filter.lt('CLOUD_COVER', cloud_threshold)
    )
    
    # Merge collections
    merged = l5_filtered.merge(l7_filtered).merge(l8_filtered).merge(l9_filtered)
    
    # Sort by date
    merged = merged.sort('system:time_start')
    
    # Apply cloud masking while QA_PIXEL is still available
    merged = mask_landsat_collection(merged)

    # Apply harmonization and reflectance scaling
    merged = harmonize_landsat_collection(merged)
    
    # Apply SLC-off flagging
    merged = apply_landsat_l7_slc_mitigation(merged)
    
    # Add spectral indices
    merged = merged.map(add_all_indices)
    
    return merged


# ============================================================================
# STEP 6: Linear Trend Analysis
# ============================================================================

def compute_ndvi_trend(collection, start_year=2000, end_year=2026):
    """
    Compute linear trend (slope and intercept) of NDVI time series using
    least squares linear regression.
    
    Args:
        collection: Landsat collection with NDVI band
        start_year: First year of analysis
        end_year: Last year of analysis
    
    Returns:
        Image with bands:
        - ndvi_trend_slope: Slope (greening/browning rate in NDVI/year)
        - ndvi_trend_offset: Intercept
        - ndvi_trend_r2: R2 coefficient (goodness of fit)
    
    Interpretation:
    - slope > 0: Long-term greening (vegetation recovery)
    - slope < 0: Long-term browning (degradation)
    - slope ≈ 0: Stable vegetation
    """
    
    # Add year as a band for regression
    def add_time_band(image):
        year = ee.Date(image.get('system:time_start')).get('year')
        return image.addBands(
            ee.Image(year).double().rename('year')
        )
    
    collection_with_time = collection.map(add_time_band)
    
    # Select NDVI and year bands
    time_series = collection_with_time.select(['year', 'NDVI'])
    
    # Fit linear regression
    linear_fit = time_series.reduce(ee.Reducer.linearFit())
    
    # Rename output bands for clarity
    slope = linear_fit.select('scale').rename('ndvi_trend_slope')
    intercept = linear_fit.select('offset').rename('ndvi_trend_offset')
    correlation = time_series.reduce(ee.Reducer.pearsonsCorrelation())
    r2 = correlation.select('correlation').pow(2).rename('ndvi_trend_r2')
    
    return slope.addBands(intercept).addBands(r2)


def classify_trend(trend_image, slope_band='ndvi_trend_slope'):
    """
    Classify NDVI trend into greening, browning, or stable.
    
    Args:
        trend_image: Output from compute_ndvi_trend()
        slope_band: Name of slope band
    
    Returns:
        Image with classification:
        - 1: Strong greening (slope > 0.01)
        - 2: Weak greening (0 < slope ≤ 0.01)
        - 3: Stable (-0.001 <= slope <= 0.001)
        - 4: Weak browning (-0.01 <= slope < -0.001)
        - 5: Strong browning (slope < -0.01)
    """
    slope = trend_image.select(slope_band)
    
    classification = ee.Image(0).where(
        slope.gt(0.01), 1
    ).where(
        slope.gt(0.001).And(slope.lte(0.01)), 2
    ).where(
        slope.gte(-0.001).And(slope.lte(0.001)), 3
    ).where(
        slope.lt(-0.001).And(slope.gte(-0.01)), 4
    ).where(
        slope.lt(-0.01), 5
    ).rename('trend_class')
    
    return classification


# ============================================================================
# STEP 7: Resilience Analysis
# ============================================================================

def compute_recovery_metrics(collection, disturbance_year=2024, 
                            pre_disturbance_years=2, post_disturbance_years=2):
    """
    Compute resilience metrics: recovery rate, recovery ratio, time to recovery.
    
    Args:
        collection: Landsat collection with NDVI
        disturbance_year: Year of disturbance (e.g., earthquake, typhoon)
        pre_disturbance_years: Years before disturbance to define baseline
        post_disturbance_years: Years after disturbance to compute recovery
    
    Returns:
        Image with resilience metrics:
        - baseline_ndvi: Mean NDVI before disturbance
        - minimum_ndvi: Minimum NDVI post-disturbance
        - recovery_ndvi: Mean NDVI after disturbance
        - recovery_ratio: recovery_ndvi / baseline_ndvi
        - recovery_rate: (recovery_ndvi - minimum_ndvi) / post_disturbance_years
    """
    
    # Pre-disturbance baseline
    pre_start = f'{disturbance_year - pre_disturbance_years}-01-01'
    pre_end = f'{disturbance_year}-01-01'
    baseline = collection.filterDate(pre_start, pre_end).select('NDVI').reduce(
        ee.Reducer.mean()
    ).rename('baseline_ndvi')
    
    # Post-disturbance recovery
    post_start = f'{disturbance_year}-01-01'
    post_end = f'{disturbance_year + post_disturbance_years}-01-01'
    post_disturbed = collection.filterDate(post_start, post_end).select('NDVI')
    
    minimum = post_disturbed.reduce(ee.Reducer.min()).rename('minimum_ndvi')
    recovery = post_disturbed.reduce(ee.Reducer.mean()).rename('recovery_ndvi')
    
    # Compute ratios and rates
    recovery_ratio = recovery.divide(baseline).rename('recovery_ratio')
    recovery_rate = recovery.subtract(minimum).divide(post_disturbance_years).rename('recovery_rate')
    
    return baseline.addBands(minimum).addBands(recovery).addBands(
        recovery_ratio
    ).addBands(recovery_rate)


def classify_resilience(resilience_image, recovery_ratio_threshold=0.8):
    """
    Classify pixels by resilience level.
    
    Args:
        resilience_image: Output from compute_recovery_metrics()
        recovery_ratio_threshold: Threshold for "recovered" (default 80%)
    
    Returns:
        Image with classes:
        - 1: High resilience (recovery_ratio > 0.8)
        - 2: Partial recovery (0.5 < recovery_ratio ≤ 0.8)
        - 3: Low recovery (0 < recovery_ratio ≤ 0.5)
        - 4: Non-recovery / permanent change (recovery_ratio ≤ 0)
    """
    
    ratio = resilience_image.select('recovery_ratio')
    
    classification = ee.Image(0).where(
        ratio.gt(recovery_ratio_threshold), 1
    ).where(
        ratio.gt(0.5).And(ratio.lte(recovery_ratio_threshold)), 2
    ).where(
        ratio.gt(0).And(ratio.lte(0.5)), 3
    ).where(
        ratio.lte(0), 4
    ).rename('resilience_class')
    
    return classification


# ============================================================================
# STEP 8: Pond Disappearance Analysis (MNDWI)
# ============================================================================

def detect_water_areas(collection, mndwi_threshold=0.1):
    """
    Detect water areas using MNDWI threshold.
    
    Args:
        collection: Landsat collection with MNDWI
        mndwi_threshold: MNDWI > threshold = water
    
    Returns:
        Binary image where 1 = water, 0 = non-water
    """
    mndwi = collection.select('MNDWI')
    water = mndwi.map(lambda img: img.gt(mndwi_threshold).rename('water'))
    return water


def compute_annual_pond_coverage(collection, year, mndwi_threshold=0.1):
    """
    Compute annual water body coverage for a specific year.
    
    Args:
        collection: Landsat collection with MNDWI
        year: Year to analyze
        mndwi_threshold: MNDWI threshold for water detection
    
    Returns:
        Binary image: 1 = water present in that year, 0 = no water
    """
    
    year_str = str(year)
    start_date = year_str + '-01-01'
    end_date = str(year + 1) + '-01-01'
    
    year_collection = collection.filterDate(start_date, end_date)
    
    # Take median MNDWI for the year
    median_mndwi = year_collection.select('MNDWI').reduce(ee.Reducer.median())
    
    # Threshold to binary water/non-water
    water_year = median_mndwi.gt(mndwi_threshold).rename(f'water_{year}')
    
    return water_year


def detect_pond_disappearance(collection, year1, year2, mndwi_threshold=0.1):
    """
    Detect where ponds disappeared between two years.
    
    Args:
        collection: Landsat collection with MNDWI
        year1: Earlier year (water present)
        year2: Later year (check for disappearance)
        mndwi_threshold: MNDWI threshold
    
    Returns:
        Binary image: 1 = pond existed in year1 but disappeared by year2
    """
    
    water_year1 = compute_annual_pond_coverage(collection, year1, mndwi_threshold)
    water_year2 = compute_annual_pond_coverage(collection, year2, mndwi_threshold)
    
    # Disappeared = water in year1 AND no water in year2
    disappeared = water_year1.And(water_year2.Not()).rename('pond_disappeared')
    
    return disappeared


# ============================================================================
# UTILITY: Geemap Visualization Helper
# ============================================================================

def add_layer_to_map(m, image, name, min_val, max_val, palette=None):
    """
    Add an image layer to a geemap Map object with visualization parameters.
    
    Args:
        m: geemap.Map instance
        image: ee.Image to visualize
        name: Layer name
        min_val: Minimum visualization value
        max_val: Maximum visualization value
        palette: Color palette (optional)
    """
    
    viz_params = {'min': min_val, 'max': max_val}
    if palette:
        viz_params['palette'] = palette
    
    m.addLayer(image, viz_params, name)


# ============================================================================
# EXAMPLES AND TESTING
# ============================================================================

if __name__ == '__main__':
    
    print("=" * 70)
    print("Week 14: Landsat Long-Term Trends & Resilience Analysis")
    print("=" * 70)
    
    # Initialize GEE
    print("\n[1] Initializing GEE...")
    if initialize_gee():
        if verify_gee_connection():
            print("✓ Ready to proceed with Week 14 analysis")
        else:
            print("✗ GEE connectivity check failed")
    else:
        print("✗ GEE initialization failed")
    
    # Example: Define ROI (Taoyuan, Taiwan)
    print("\n[2] Defining region of interest (Taoyuan)...")
    taoyuan_roi = ee.Geometry.Rectangle([120.8, 24.9, 121.2, 25.2])
    print(f"   ROI: Taoyuan region (lon: 120.8-121.2, lat: 24.9-25.2)")
    
    # Example: Load Landsat collection
    print("\n[3] Loading Landsat collection (2000-2026)...")
    try:
        ls_collection = load_landsat_collection(
            start_date='2000-01-01',
            end_date='2026-12-31',
            roi_geometry=taoyuan_roi,
            cloud_threshold=20
        )
        print(f"   ✓ Collection loaded")
        
        # Check image count
        count = ls_collection.size().getInfo()
        print(f"   Total images: {count}")
        
    except Exception as e:
        print(f"   ✗ Error loading collection: {e}")
    
    # Example: Compute NDVI trend
    print("\n[4] Computing NDVI trend (2000-2026)...")
    try:
        ndvi_trend = compute_ndvi_trend(ls_collection)
        print("   ✓ NDVI trend computed")
        
        # Get sample values
        sample = ndvi_trend.sample(taoyuan_roi, 1000).first().getInfo()
        print(f"   Sample trend slope: {sample.get('ndvi_trend_slope')}")
        
    except Exception as e:
        print(f"   ✗ Error computing trend: {e}")
    
    print("\n" + "=" * 70)
    print("Setup complete! Ready for Week 14 lab exercise.")
    print("=" * 70)
