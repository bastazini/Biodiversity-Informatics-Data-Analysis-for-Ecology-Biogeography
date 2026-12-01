library(leaflet)

# Define a colour scale for species richness (S)
# Colours range from light yellow (few species) to dark blue (many species)
pal <- colorNumeric(
  palette = c("lightyellow", "darkblue"),
  domain = birds$S
)

# Create the interactive map using the birds dataset
leaflet(birds) |>
  
  # Add OpenStreetMap background tiles
  addTiles() |>
  
  # Add a circle for each bird sampling patch
  addCircleMarkers(
    lng = ~Lon, lat = ~Lat,  # Geographic coordinates of each patch
    
    # Circle size is proportional to patch area
    radius = ~4 + 12 * sqrt(Area / max(Area)),
    
    # Circle colour represents species richness
    fillColor = ~pal(S),
    fillOpacity = 0.9,        # Transparency of circle filling
    
    # Circle outline
    color = "grey20",
    weight = 1,
    
    # Display patch information when clicking/hovering over a circle
    label = ~paste0(Patch, ": ", S, " species, ", round(Area), " m2")
  ) |>
  
  # Add a colour legend showing species richness
  addLegend(
    "bottomright",           # Position of the legend on the map
    pal = pal,              # Use the same colour scale as the circles
    values = ~S,            # Values used to define the colour gradient
    title = "Species richness"
  )