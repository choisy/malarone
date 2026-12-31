function Image(img)
  local max_width = 8
  local max_height = 5.72

  -- Read the original image dimensions
  local _, contents = pandoc.mediabag.fetch(img.src)
  local size = pandoc.image.size(contents)

  -- Calculate the aspect ratio
  local ratio = size.width / size.height

  -- Calculate the width that satisfies both constraints
  local width = math.min(max_width, max_height * ratio)

  -- Assign the width if not explicitly specified
  if not img.attributes["width"] then
    img.attributes["width"] = string.format("%.4fcm", width)
  end

  return img
end