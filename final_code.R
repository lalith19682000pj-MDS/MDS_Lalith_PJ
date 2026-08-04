library(tidyverse)

# Target Fossil A: common fossil
n_target_A <- 10000

# Target Fossil B: rare fossil
n_target_B <- 2000

# Exotic marker particles
n_markers <- 5000

# Region dimensions
region_min <- 0
region_max <- 1

# Total area of the simulated region
area <- (region_max - region_min)^2

# Field-of-view size
fov_size <- 0.05

# Number of selected FOVs per simulation
n_fovs <- 100

# Number of repeated simulation iterations
n_iterations <- 2000

# Random seed for reproducibility
set.seed(1933179)

# Cluster parameters
# Number of cluster centers
n_clusters <- 6

# Proportion of target particles generated around clusters
cluster_fraction <- 0.70

# Remaining 30 percent of target particles are spread uniformly
# Controls how tightly particles gather around cluster centers
cluster_sd <- 0.035

# True concentrations
true_concentration_A <- n_target_A / area
true_concentration_B <- n_target_B / area

cat("\nTRUE CONCENTRATIONS\n")
cat("Target Fossil A:", true_concentration_A, "\n")
cat("Target Fossil B:", true_concentration_B, "\n")
cat("Marker particles:", n_markers, "\n\n")


# Output saving setup
run_id <- format(
  Sys.time(),
  "%Y-%m-%d_%H-%M-%S"
)
output_dir <- file.path(
  "outputs",
  paste0("final_project_run_", run_id)
)
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
log_file <- file.path(
  output_dir,
  "console_output.txt"
)
sink(
  log_file,
  split = TRUE
)
cat("Simulation started:", as.character(Sys.time()), "\n")
cat("Output folder:", output_dir, "\n\n")

# Function to save plots
save_plot <- function(
    plot_object,
    file_name,
    width = 8,
    height = 6,
    dpi = 300
) {
  
  ggsave(
    filename = file.path(output_dir, file_name),
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi
  )
}

# Function to save CSV tables
save_table <- function(
    table_object,
    file_name
) {
  
  write_csv(
    table_object,
    file.path(output_dir, file_name)
  )
}

# Create the 20 x 20 FOV grid
n_cells_per_side <- round(
  (region_max - region_min) / fov_size
)

fov_grid <- expand_grid(
  x_cell = 1:n_cells_per_side,
  y_cell = 1:n_cells_per_side
) %>%
  mutate(
    fov_id = row_number(),
    
    x_min = region_min +
      (x_cell - 1) * fov_size,
    
    x_max = x_min + fov_size,
    
    y_min = region_min +
      (y_cell - 1) * fov_size,
    
    y_max = y_min + fov_size
  )

cat("GRID INFORMATION\n")
cat("Cells per side:", n_cells_per_side, "\n")
cat("Total possible FOVs:", nrow(fov_grid), "\n\n")


# Fast grid-cell counting function
count_particles_fast <- function(
    particles,
    count_name
) {
  
  particles %>%
    
    mutate(
      
      x_cell = as.integer(
        pmin(
          floor(
            (x - region_min) / fov_size
          ) + 1,
          n_cells_per_side
        )
      ),
      
      y_cell = as.integer(
        pmin(
          floor(
            (y - region_min) / fov_size
          ) + 1,
          n_cells_per_side
        )
      )
    ) %>%
    
    count(
      x_cell,
      y_cell,
      name = count_name
    ) %>%
    
    left_join(
      fov_grid %>%
        select(
          fov_id,
          x_cell,
          y_cell
        ),
      
      by = c(
        "x_cell",
        "y_cell"
      )
    ) %>%
    
    select(
      fov_id,
      all_of(count_name)
    )
}

# Function to generate uniform particles
generate_uniform_particles <- function(
    n_particles
) {
  
  tibble(
    x = runif(
      n_particles,
      min = region_min,
      max = region_max
    ),
    
    y = runif(
      n_particles,
      min = region_min,
      max = region_max
    )
  )
}


# Function to generate cluster centers
generate_cluster_centres <- function(
    n_clusters
) {
  
  tibble(
    cluster_id = 1:n_clusters,
    
    centre_x = runif(
      n_clusters,
      min = region_min,
      max = region_max
    ),
    
    centre_y = runif(
      n_clusters,
      min = region_min,
      max = region_max
    )
  )
}


# Function to generate clustered particles
generate_clustered_particles <- function(
    n_particles,
    cluster_centres,
    cluster_fraction,
    cluster_sd
) {
  
  # Number of clustered particles
  n_clustered <- round(
    n_particles * cluster_fraction
  )
  
  # Number of background particles
  n_background <- n_particles - n_clustered
  
  # Generate clustered particles
  clustered_particles <- tibble()
  
  while (nrow(clustered_particles) < n_clustered) {
    
    n_needed <- n_clustered -
      nrow(clustered_particles)
    
    new_particles <- tibble(
      
      cluster_id = sample(
        cluster_centres$cluster_id,
        size = n_needed,
        replace = TRUE
      )
      
    ) %>%
      
      left_join(
        cluster_centres,
        by = "cluster_id"
      ) %>%
      
      mutate(
        
        x = rnorm(
          n_needed,
          mean = centre_x,
          sd = cluster_sd
        ),
        
        y = rnorm(
          n_needed,
          mean = centre_y,
          sd = cluster_sd
        )
      ) %>%
      
      filter(
        x >= region_min,
        x <= region_max,
        y >= region_min,
        y <= region_max
      ) %>%
      
      select(
        x,
        y
      )
    
    clustered_particles <- bind_rows(
      clustered_particles,
      new_particles
    )
  }
  
  clustered_particles <- clustered_particles %>%
    slice(1:n_clustered)
  
  # Generate uniform background particles
  background_particles <- generate_uniform_particles(
    n_background
  )
  
  # Combine clustered and background particles
  bind_rows(
    clustered_particles,
    background_particles
  )
}

# Calibration and extrapolation split designs
split_designs <- tibble(
  
  n_calibration = c(
    10,
    20,
    30,
    40,
    50,
    60,
    70,
    80,
    90
  )
  
) %>%
  
  mutate(
    
    n_extrapolation =
      n_fovs - n_calibration,
    
    split_label = paste0(
      n_calibration,
      "/",
      n_extrapolation
    ),
    
    calibration_fraction =
      n_calibration / n_fovs,
    
    extrapolation_fraction =
      n_extrapolation / n_fovs
  )

cat("SPLIT DESIGNS\n")
print(split_designs)

save_table(
  split_designs,
  "01_split_designs.csv"
)

# Generate data for visualisation
# Uniform Target A
uniform_A_example <- generate_uniform_particles(
  n_target_A
) %>%
  mutate(
    fossil_type = "Target A - Common",
    distribution = "Uniform"
  )

# Uniform Target B
uniform_B_example <- generate_uniform_particles(
  n_target_B
) %>%
  mutate(
    fossil_type = "Target B - Rare",
    distribution = "Uniform"
  )

# Uniform markers
markers_example <- generate_uniform_particles(
  n_markers
) %>%
  mutate(
    fossil_type = "Exotic Marker",
    distribution = "Uniform"
  )

# Shared example cluster centres
example_cluster_centres <- generate_cluster_centres(
  n_clusters
)

# Clustered Target A
clustered_A_example <- generate_clustered_particles(
  n_particles = n_target_A,
  cluster_centres = example_cluster_centres,
  cluster_fraction = cluster_fraction,
  cluster_sd = cluster_sd
) %>%
  mutate(
    fossil_type = "Target A - Common",
    distribution = "Clustered"
  )

# Clustered Target B
clustered_B_example <- generate_clustered_particles(
  n_particles = n_target_B,
  cluster_centres = example_cluster_centres,
  cluster_fraction = cluster_fraction,
  cluster_sd = cluster_sd
) %>%
  mutate(
    fossil_type = "Target B - Rare",
    distribution = "Clustered"
  )


# Plot uniform targets and markers
uniform_example_plot_data <- bind_rows(
  uniform_A_example,
  uniform_B_example,
  markers_example
)

p_uniform_distribution <- ggplot(
  uniform_example_plot_data,
  aes(
    x = x,
    y = y,
    color = fossil_type,
    shape = fossil_type
  )
) +
  
  geom_point(
    size = 1.3,
    alpha = 0.55
  ) +
  
  coord_fixed() +
  
  theme_minimal() +
  
  labs(
    title = "Uniform Distribution: Two Target Fossils and Markers",
    subtitle = "Common target, rare target, and markers are uniformly distributed",
    x = "X Coordinate",
    y = "Y Coordinate",
    color = "Particle type",
    shape = "Particle type"
  )

print(p_uniform_distribution)

save_plot(
  p_uniform_distribution,
  "01_uniform_two_targets_and_markers.png",
  width = 9,
  height = 7
)


# Plot clustered targets and uniform markers
clustered_example_plot_data <- bind_rows(
  clustered_A_example,
  clustered_B_example,
  markers_example
)

p_clustered_distribution <- ggplot(
  clustered_example_plot_data,
  aes(
    x = x,
    y = y,
    color = fossil_type,
    shape = fossil_type
  )
) +
  
  geom_point(
    size = 1.3,
    alpha = 0.55
  ) +
  
  coord_fixed() +
  
  theme_minimal() +
  
  labs(
    title = "Clustered Targets with Uniform Markers",
    subtitle = "Both fossil types are partly clustered; markers remain uniform",
    x = "X Coordinate",
    y = "Y Coordinate",
    color = "Particle type",
    shape = "Particle type"
  )

print(p_clustered_distribution)

save_plot(
  p_clustered_distribution,
  "02_clustered_two_targets_uniform_markers.png",
  width = 9,
  height = 7
)


# Plot uniform versus clustered target comparison
scenario_plot_data <- bind_rows(
  uniform_A_example,
  uniform_B_example,
  clustered_A_example,
  clustered_B_example
)

p_uniform_vs_clustered <- ggplot(
  scenario_plot_data,
  aes(
    x = x,
    y = y,
    color = fossil_type
  )
) +
  
  geom_point(
    size = 1,
    alpha = 0.55
  ) +
  
  facet_wrap(
    ~ distribution
  ) +
  
  coord_fixed() +
  
  theme_minimal() +
  
  labs(
    title = "Target Distribution Comparison",
    subtitle = "Uniform baseline versus clustered target distribution",
    x = "X Coordinate",
    y = "Y Coordinate",
    color = "Target fossil type"
  )

print(p_uniform_vs_clustered)

save_plot(
  p_uniform_vs_clustered,
  "03_uniform_vs_clustered_targets.png",
  width = 11,
  height = 6
)



# Nearest-neighbour spread diagnostic
max_nn_points <- 2000

select_nn_points <- function(
    particles,
    max_points = max_nn_points
) {
  
  if (nrow(particles) <= max_points) {
    
    return(
      particles %>%
        select(
          x,
          y
        )
    )
  }
  
  selected_indices <- unique(
    round(
      seq(
        from = 1,
        to = nrow(particles),
        length.out = max_points
      )
    )
  )
  
  particles %>%
    slice(
      selected_indices
    ) %>%
    select(
      x,
      y
    )
}


# Calculate nearest-neighbour distances for one particle group
calculate_nearest_neighbour <- function(
    particles,
    particle_group,
    distribution_scenario
) {
  
  nn_points <- select_nn_points(
    particles,
    max_points = max_nn_points
  )
  
  distance_matrix <- as.matrix(
    dist(
      nn_points %>%
        select(
          x,
          y
        )
    )
  )
  
  diag(distance_matrix) <- NA
  
  nearest_distances <- apply(
    distance_matrix,
    1,
    min,
    na.rm = TRUE
  )
  
  lambda <- nrow(nn_points) / area
  
  theoretical_mean_nn <- 1 / (
    2 * sqrt(lambda)
  )
  
  tibble(
    
    distribution =
      distribution_scenario,
    
    particle_group =
      particle_group,
    
    n_points_used =
      nrow(nn_points),
    
    lambda =
      lambda,
    
    theoretical_uniform_mean_nn =
      theoretical_mean_nn,
    
    nearest_neighbour_distance =
      nearest_distances
  )
}


# Calculate nearest-neighbour distances for target fossils
nearest_neighbour_distances <- bind_rows(
  
  calculate_nearest_neighbour(
    uniform_A_example,
    "Target A - Common",
    "Uniform"
  ),
  
  calculate_nearest_neighbour(
    uniform_B_example,
    "Target B - Rare",
    "Uniform"
  ),
  
  calculate_nearest_neighbour(
    clustered_A_example,
    "Target A - Common",
    "Clustered"
  ),
  
  calculate_nearest_neighbour(
    clustered_B_example,
    "Target B - Rare",
    "Clustered"
  )
)


# Summarise nearest-neighbour spread
nearest_neighbour_summary <- nearest_neighbour_distances %>%
  
  group_by(
    distribution,
    particle_group
  ) %>%
  
  summarise(
    
    n_points_used =
      first(n_points_used),
    
    lambda =
      first(lambda),
    
    mean_nearest_neighbour_distance =
      mean(
        nearest_neighbour_distance,
        na.rm = TRUE
      ),
    
    median_nearest_neighbour_distance =
      median(
        nearest_neighbour_distance,
        na.rm = TRUE
      ),
    
    sd_nearest_neighbour_distance =
      sd(
        nearest_neighbour_distance,
        na.rm = TRUE
      ),
    
    theoretical_uniform_mean_nn =
      first(theoretical_uniform_mean_nn),
    
    ratio_to_uniform_reference =
      mean_nearest_neighbour_distance /
      first(theoretical_uniform_mean_nn),
    
    .groups = "drop"
  )


cat("\nNEAREST-NEIGHBOUR SPREAD SUMMARY\n")
print(nearest_neighbour_summary)


save_table(
  nearest_neighbour_summary,
  "02_nearest_neighbour_spread_summary.csv"
)


saveRDS(
  nearest_neighbour_distances,
  file.path(
    output_dir,
    "02_nearest_neighbour_distances.rds"
  )
)


# Create Diggle uniform reference density curve
nearest_neighbour_reference <- nearest_neighbour_distances %>%
  
  distinct(
    distribution,
    particle_group,
    lambda
  ) %>%
  
  group_by(
    distribution,
    particle_group,
    lambda
  ) %>%
  
  reframe(
    
    r = seq(
      from = 0,
      to = max(
        nearest_neighbour_distances$nearest_neighbour_distance,
        na.rm = TRUE
      ),
      length.out = 200
    ),
    
    theoretical_density =
      2 * pi * lambda * r *
      exp(
        -pi * lambda * r^2
      )
  )


# Plot nearest-neighbour distances against Diggle's uniform reference curve
p_nearest_neighbour <- ggplot(
  nearest_neighbour_distances,
  aes(
    x = nearest_neighbour_distance
  )
) +
  
  geom_histogram(
    aes(
      y = after_stat(density)
    ),
    bins = 40,
    alpha = 0.55
  ) +
  
  geom_line(
    data = nearest_neighbour_reference,
    aes(
      x = r,
      y = theoretical_density
    ),
    linetype = "dashed",
    linewidth = 1
  ) +
  
  facet_grid(
    particle_group ~ distribution,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Nearest-Neighbour Distance Comparison",
    subtitle = "Dashed curve shows Diggle's uniform spatial reference for the same point intensity",
    x = "Nearest-neighbour distance",
    y = "Density"
  )


print(p_nearest_neighbour)


save_plot(
  p_nearest_neighbour,
  "04_nearest_neighbour_uniform_reference_comparison.png",
  width = 12,
  height = 8
)


# Function to calculate one target estimate
calculate_target_estimate <- function(
    selected_fovs_counts,
    target_count_column,
    target_type,
    true_concentration,
    distribution_scenario,
    n_calibration,
    n_extrapolation,
    iteration_number
) {
  
  # Calibration FOVs
  calibration_fovs <- selected_fovs_counts[
    1:n_calibration,
  ]
  
  # Extrapolation FOVs
  extrapolation_fovs <- selected_fovs_counts[
    (n_calibration + 1):n_fovs,
  ]
  
  # Mean target count per calibration FOV
  mean_targets <- mean(
    calibration_fovs[[target_count_column]]
  )
  
  # Total markers in extrapolation FOVs
  markers_in_fovs <- sum(
    extrapolation_fovs$marker_count
  )
  
  # Estimated target particles across extrapolation FOVs
  estimated_targets <- mean_targets *
    n_extrapolation
  
  # Final FOVS concentration estimate
  if (markers_in_fovs > 0) {
    
    estimate <- (
      estimated_targets *
        n_markers
    ) /
      (
        markers_in_fovs *
          area
      )
    
  } else {
    
    estimate <- NA_real_
  }
  
  tibble(
    
    iteration = iteration_number,
    
    distribution = distribution_scenario,
    
    target_type = target_type,
    
    n_calibration = n_calibration,
    
    n_extrapolation = n_extrapolation,
    
    split_label = paste0(
      n_calibration,
      "/",
      n_extrapolation
    ),
    
    true_concentration = true_concentration,
    
    estimate = estimate,
    
    absolute_error = abs(
      estimate - true_concentration
    ),
    
    relative_error = abs(
      estimate - true_concentration
    ) / true_concentration,
    
    markers_in_fovs = markers_in_fovs,
    
    mean_targets = mean_targets
  )
}


# Main simulation
cat("\nSTARTING FINAL PROJECT SIMULATION\n\n")

cat(
  "Each iteration uses:\n",
  "- Same selected FOVs across all splits\n",
  "- Same markers across both scenarios\n",
  "- Shared cluster centres for common and rare clustered targets\n",
  "- Fast grid-cell counting\n\n"
)

start_t <- Sys.time()

all_results_list <- vector(
  "list",
  n_iterations
)

for (i in 1:n_iterations) {
  
  # Step 1: Generate one uniform marker distribution
  markers <- generate_uniform_particles(
    n_markers
  )
  
  marker_counts <- count_particles_fast(
    markers,
    "marker_count"
  )
  
  # Step 2: Generate uniform targets
  uniform_A <- generate_uniform_particles(
    n_target_A
  )
  
  uniform_B <- generate_uniform_particles(
    n_target_B
  )
  
  uniform_A_counts <- count_particles_fast(
    uniform_A,
    "uniform_A_count"
  )
  
  uniform_B_counts <- count_particles_fast(
    uniform_B,
    "uniform_B_count"
  )
  
  # Step 3: Generate shared cluster centres
  cluster_centres <- generate_cluster_centres(
    n_clusters
  )
  
  # Step 4: Generate clustered targets
  clustered_A <- generate_clustered_particles(
    n_particles = n_target_A,
    cluster_centres = cluster_centres,
    cluster_fraction = cluster_fraction,
    cluster_sd = cluster_sd
  )
  
  clustered_B <- generate_clustered_particles(
    n_particles = n_target_B,
    cluster_centres = cluster_centres,
    cluster_fraction = cluster_fraction,
    cluster_sd = cluster_sd
  )
  
  clustered_A_counts <- count_particles_fast(
    clustered_A,
    "clustered_A_count"
  )
  
  clustered_B_counts <- count_particles_fast(
    clustered_B,
    "clustered_B_count"
  )
  
  # Step 5: Select one set of 100 FOVs
  # The same selected FOVs are used for all nine splits,
  selected_fovs_counts <- fov_grid %>%
    
    slice_sample(
      n = n_fovs
    ) %>%
    
    mutate(
      random_order = runif(n())
    ) %>%
    
    arrange(
      random_order
    ) %>%
    
    mutate(
      selected_order = row_number()
    ) %>%
    
    left_join(
      marker_counts,
      by = "fov_id"
    ) %>%
    
    left_join(
      uniform_A_counts,
      by = "fov_id"
    ) %>%
    
    left_join(
      uniform_B_counts,
      by = "fov_id"
    ) %>%
    
    left_join(
      clustered_A_counts,
      by = "fov_id"
    ) %>%
    
    left_join(
      clustered_B_counts,
      by = "fov_id"
    ) %>%
    
    mutate(
      
      marker_count =
        replace_na(marker_count, 0),
      
      uniform_A_count =
        replace_na(uniform_A_count, 0),
      
      uniform_B_count =
        replace_na(uniform_B_count, 0),
      
      clustered_A_count =
        replace_na(clustered_A_count, 0),
      
      clustered_B_count =
        replace_na(clustered_B_count, 0)
    )
  
  # Step 6: Test all nine calibration/extrapolation splits
  iteration_results <- map_dfr(
    
    1:nrow(split_designs),
    
    function(j) {
      
      current_calibration <-
        split_designs$n_calibration[j]
      
      current_extrapolation <-
        split_designs$n_extrapolation[j]
      
      bind_rows(
        
        # Uniform Target A: common fossil
        calculate_target_estimate(
          
          selected_fovs_counts =
            selected_fovs_counts,
          
          target_count_column =
            "uniform_A_count",
          
          target_type =
            "Target A - Common",
          
          true_concentration =
            true_concentration_A,
          
          distribution_scenario =
            "Uniform",
          
          n_calibration =
            current_calibration,
          
          n_extrapolation =
            current_extrapolation,
          
          iteration_number = i
        ),
        
        # Uniform Target B: rare fossil
        calculate_target_estimate(
          
          selected_fovs_counts =
            selected_fovs_counts,
          
          target_count_column =
            "uniform_B_count",
          
          target_type =
            "Target B - Rare",
          
          true_concentration =
            true_concentration_B,
          
          distribution_scenario =
            "Uniform",
          
          n_calibration =
            current_calibration,
          
          n_extrapolation =
            current_extrapolation,
          
          iteration_number = i
        ),
        
        # Clustered Target A: common fossil
        calculate_target_estimate(
          
          selected_fovs_counts =
            selected_fovs_counts,
          
          target_count_column =
            "clustered_A_count",
          
          target_type =
            "Target A - Common",
          
          true_concentration =
            true_concentration_A,
          
          distribution_scenario =
            "Clustered",
          
          n_calibration =
            current_calibration,
          
          n_extrapolation =
            current_extrapolation,
          
          iteration_number = i
        ),
        
        # Clustered Target B: rare fossil
        calculate_target_estimate(
          
          selected_fovs_counts =
            selected_fovs_counts,
          
          target_count_column =
            "clustered_B_count",
          
          target_type =
            "Target B - Rare",
          
          true_concentration =
            true_concentration_B,
          
          distribution_scenario =
            "Clustered",
          
          n_calibration =
            current_calibration,
          
          n_extrapolation =
            current_extrapolation,
          
          iteration_number = i
        )
      )
    }
  )
  
  all_results_list[[i]] <- iteration_results
  
  # Progress message every 100 iterations
  if (i %% 100 == 0) {
    
    cat(
      "Completed",
      i,
      "of",
      n_iterations,
      "iterations\n"
    )
  }
}

end_t <- Sys.time()

cat("\nTOTAL RUNTIME\n")
print(end_t - start_t)


# Combine all simulation results
all_results <- bind_rows(
  all_results_list
)

cat("\nFirst rows of full simulation results:\n")

print(
  head(all_results)
)

save_table(
  all_results,
  "04_all_final_simulation_results.csv"
)

saveRDS(
  all_results,
  file.path(
    output_dir,
    "04_all_final_simulation_results.rds"
  )
)

# Summarise each scenario, target type, and split
summary_results <- all_results %>%
  
  group_by(
    distribution,
    target_type,
    n_calibration,
    n_extrapolation,
    split_label
  ) %>%
  
  summarise(
    
    true_concentration =
      first(true_concentration),
    
    mean_estimate =
      mean(estimate, na.rm = TRUE),
    
    median_estimate =
      median(estimate, na.rm = TRUE),
    
    sd_estimate =
      sd(estimate, na.rm = TRUE),
    
    mean_absolute_error =
      mean(absolute_error, na.rm = TRUE),
    
    mean_relative_error =
      mean(relative_error, na.rm = TRUE),
    
    bias =
      mean(estimate, na.rm = TRUE) -
      first(true_concentration),
    
    bias_percent =
      (
        (
          mean(estimate, na.rm = TRUE) -
            first(true_concentration)
        ) /
          first(true_concentration)
      ) * 100,
    
    coefficient_of_variation =
      sd(estimate, na.rm = TRUE) /
      mean(estimate, na.rm = TRUE),
    
    mean_markers_in_fovs =
      mean(
        markers_in_fovs,
        na.rm = TRUE
      ),
    
    sd_markers_in_fovs =
      sd(
        markers_in_fovs,
        na.rm = TRUE
      ),
    
    mean_targets_per_calibration_fov =
      mean(
        mean_targets,
        na.rm = TRUE
      ),
    
    sd_targets_per_calibration_fov =
      sd(
        mean_targets,
        na.rm = TRUE
      ),
    
    lower_95 =
      quantile(
        estimate,
        0.025,
        na.rm = TRUE
      ),
    
    upper_95 =
      quantile(
        estimate,
        0.975,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nSUMMARY RESULTS\n")
print(summary_results)

save_table(
  summary_results,
  "05_final_summary_results.csv"
)

saveRDS(
  summary_results,
  file.path(
    output_dir,
    "05_final_summary_results.rds"
  )
)

# Identify the most stable split for each scenario
best_splits <- summary_results %>%
  
  group_by(
    distribution,
    target_type
  ) %>%
  
  arrange(
    coefficient_of_variation,
    mean_relative_error
  ) %>%
  
  slice(1) %>%
  
  ungroup()

cat("\nMOST STABLE SPLITS\n")
print(best_splits)

save_table(
  best_splits,
  "06_best_splits_by_scenario_and_target.csv"
)

# Rank all splits by coefficient of variation
split_rankings <- summary_results %>%
  
  group_by(
    distribution,
    target_type
  ) %>%
  
  arrange(
    coefficient_of_variation
  ) %>%
  
  mutate(
    stability_rank = row_number()
  ) %>%
  
  ungroup()

save_table(
  split_rankings,
  "07_all_split_rankings.csv"
)

# Plot mean relative error across splits
p_relative_error <- ggplot(
  summary_results,
  aes(
    x = n_calibration,
    y = mean_relative_error,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_line(
    linewidth = 1.2
  ) +
  
  geom_point(
    size = 3
  ) +
  
  facet_wrap(
    ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Relative Error Across FOV Splits",
    subtitle = "Uniform versus clustered target distributions",
    x = "Number of calibration FOVs",
    y = "Mean relative error",
    linetype = "Distribution"
  )

print(p_relative_error)

save_plot(
  p_relative_error,
  "08_relative_error_uniform_vs_clustered.png",
  width = 10,
  height = 6
)

# Plot coefficient of variation across splits
p_cv <- ggplot(
  summary_results,
  aes(
    x = n_calibration,
    y = coefficient_of_variation,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_line(
    linewidth = 1.2
  ) +
  
  geom_point(
    size = 3
  ) +
  
  facet_wrap(
    ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Estimate Stability Across FOV Splits",
    subtitle = "Lower coefficient of variation means greater stability",
    x = "Number of calibration FOVs",
    y = "Coefficient of variation",
    linetype = "Distribution"
  )

print(p_cv)

save_plot(
  p_cv,
  "09_cv_uniform_vs_clustered.png",
  width = 10,
  height = 6
)

# Plot mean estimate across splits
p_mean_estimate <- ggplot(
  summary_results,
  aes(
    x = n_calibration,
    y = mean_estimate,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_line(
    linewidth = 1.2
  ) +
  
  geom_point(
    size = 3
  ) +
  
  facet_wrap(
    ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Mean FOVS Estimates Across Split Designs",
    subtitle = "Uniform versus clustered target distributions",
    x = "Number of calibration FOVs",
    y = "Mean estimated concentration",
    linetype = "Distribution"
  )

print(p_mean_estimate)

save_plot(
  p_mean_estimate,
  "10_mean_estimates_uniform_vs_clustered.png",
  width = 10,
  height = 6
)

# Plot bias percentage across splits
p_bias <- ggplot(
  summary_results,
  aes(
    x = n_calibration,
    y = bias_percent,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  
  geom_line(
    linewidth = 1.2
  ) +
  
  geom_point(
    size = 3
  ) +
  
  facet_wrap(
    ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Bias Across FOV Split Designs",
    subtitle = "Zero represents no systematic bias",
    x = "Number of calibration FOVs",
    y = "Bias percentage",
    linetype = "Distribution"
  )

print(p_bias)

save_plot(
  p_bias,
  "11_bias_uniform_vs_clustered.png",
  width = 10,
  height = 6
)

# Plot target calibration variability
p_target_variability <- ggplot(
  summary_results,
  aes(
    x = n_calibration,
    y = sd_targets_per_calibration_fov,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_line(
    linewidth = 1.2
  ) +
  
  geom_point(
    size = 3
  ) +
  
  facet_wrap(
    ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Target Calibration Variability",
    subtitle = "Comparison of uniform and clustered targets",
    x = "Number of calibration FOVs",
    y = "SD of mean target count",
    linetype = "Distribution"
  )

print(p_target_variability)

save_plot(
  p_target_variability,
  "12_target_calibration_variability.png",
  width = 10,
  height = 6
)

# Plot best split comparison
p_best_splits <- ggplot(
  best_splits,
  aes(
    x = interaction(
      distribution,
      target_type,
      sep = "\n"
    ),
    y = coefficient_of_variation
  )
) +
  
  geom_col() +
  
  geom_text(
    aes(
      label = split_label
    ),
    vjust = -0.5,
    size = 4
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Most Stable Split for Each Scenario",
    subtitle = "Labels show calibration/extrapolation split",
    x = "Scenario and target fossil type",
    y = "Coefficient of variation"
  )

print(p_best_splits)

save_plot(
  p_best_splits,
  "13_best_split_comparison.png",
  width = 10,
  height = 6
)

# Overall uniform versus clustered performance comparison
overall_comparison <- summary_results %>%
  
  group_by(
    distribution,
    target_type
  ) %>%
  
  summarise(
    
    average_relative_error =
      mean(mean_relative_error),
    
    average_cv =
      mean(coefficient_of_variation),
    
    average_absolute_bias =
      mean(abs(bias_percent)),
    
    .groups = "drop"
  )

save_table(
  overall_comparison,
  "08_overall_uniform_vs_clustered_comparison.csv"
)


# Plot overall relative error comparison

p_overall_error <- ggplot(
  overall_comparison,
  aes(
    x = distribution,
    y = average_relative_error,
    fill = target_type
  )
) +
  
  geom_col(
    position = "dodge"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Overall Relative Error: Uniform vs Clustered",
    subtitle = "Average performance across all split designs",
    x = "Target distribution",
    y = "Average mean relative error",
    fill = "Target fossil type"
  )

print(p_overall_error)

save_plot(
  p_overall_error,
  "14_overall_relative_error_comparison.png",
  width = 9,
  height = 6
)

# Combined long-form result plot
combined_results_long <- summary_results %>%
  
  select(
    distribution,
    target_type,
    n_calibration,
    split_label,
    mean_relative_error,
    coefficient_of_variation,
    bias_percent
  ) %>%
  
  pivot_longer(
    
    cols = c(
      mean_relative_error,
      coefficient_of_variation,
      bias_percent
    ),
    
    names_to = "metric",
    
    values_to = "value"
  ) %>%
  
  mutate(
    
    metric = recode(
      
      metric,
      
      mean_relative_error =
        "Mean relative error",
      
      coefficient_of_variation =
        "Coefficient of variation",
      
      bias_percent =
        "Bias percentage"
    )
  )

p_combined <- ggplot(
  combined_results_long,
  aes(
    x = n_calibration,
    y = value,
    linetype = distribution,
    group = distribution
  )
) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 2.5
  ) +
  
  facet_grid(
    metric ~ target_type,
    scales = "free_y"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Overall FOVS Performance Comparison",
    subtitle = "Uniform vs clustered distributions and common vs rare fossils",
    x = "Number of calibration FOVs",
    y = "Metric value",
    linetype = "Distribution"
  )

print(p_combined)

save_plot(
  p_combined,
  "15_combined_final_comparison.png",
  width = 12,
  height = 10
)

# Save workspace objects
save(
  
  all_results,
  summary_results,
  best_splits,
  split_rankings,
  overall_comparison,
  split_designs,
  fov_grid,
  
  uniform_A_example,
  uniform_B_example,
  clustered_A_example,
  clustered_B_example,
  markers_example,
  
  nearest_neighbour_distances,
  nearest_neighbour_summary,
  nearest_neighbour_reference,
  
  file = file.path(
    output_dir,
    "final_project_workspace.RData"
  )
)

# Save session information
writeLines(
  
  capture.output(
    sessionInfo()
  ),
  
  file.path(
    output_dir,
    "session_info.txt"
  )
)

# Final console summary
cat("\nFINAL SIMULATION COMPLETE\n\n")

cat("Most stable splits:\n")

print(
  best_splits %>%
    select(
      distribution,
      target_type,
      split_label,
      mean_estimate,
      mean_relative_error,
      coefficient_of_variation,
      bias_percent
    )
)

cat("\nOverall uniform vs clustered comparison:\n")

print(overall_comparison)

cat("\nAll outputs saved in:\n")
cat(output_dir, "\n")

cat("\nSimulation finished at:\n")
cat(as.character(Sys.time()), "\n")

# Close console output file
sink()