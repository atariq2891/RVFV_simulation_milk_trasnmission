results1<-results

Q1 <- quantile(results$total_inf, 0.25)
Q3 <- quantile(results$total_inf, 0.75)
results$total_inf<- (results$milk_inf+results$vector_inf)
mean(results$total_inf)
sd(results$total_inf)
mean(results$milk_inf)
sd(results$milk_inf)
mean(results$vector_inf)
sd(results$vector_inf)
mean(results$vector_cow_inf)
sd(results$vector_cow_inf)

library(corrplot)

##############Human infections#####################


results1 %>%
  mutate(month = floor_date(Date, unit = "month")) %>%
  group_by(month) %>%
  summarise(
    vector_infs = sum(vector_inf, na.rm = TRUE),
    milk_infs = sum(milk_inf, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(month) %>%
  slice(-1, -2) %>%  # Remove first month/bar
  pivot_longer(
    cols = c(vector_infs, milk_infs),
    names_to = "source",
    values_to = "infections"
  ) %>%
  ggplot(aes(x = month, y = infections, fill = source)) +
  geom_col(position = "stack") +
  coord_cartesian(ylim = c(0, 10)) +
  scale_fill_manual(
    values = c(
      "milk_infs" = "red",
      "vector_infs" = "turquoise2"
    ),
    labels = c(
      "Milk infections",
      "Vector infections"
    )
  ) +
  labs(
    x = "Time (months)",
    y = "Simulated RVFV incidence",
    fill = "Source"
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "transparent", colour = NA),
    plot.background = element_rect(fill = "transparent", colour = NA),
    text = element_text(size = 35),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", linewidth = 1)
  )


sum(results$vector_inf)
sum(results$milk_inf)
sum(results$vector_cow_inf)


#######cow infections##########################

results1 %>%
  mutate(month = floor_date(Date, unit = "month")) %>%
  group_by(month) %>%
  summarise(cow_infs = sum(vector_cow_inf, na.rm = TRUE), .groups = "drop") %>%
  slice(-1, -2) %>% 
  ggplot(aes(x = month, y = cow_infs)) +
  geom_col(fill = "green", color = "green") +
  coord_cartesian(ylim = c(0, 20)) +
  labs(
    x = "Time (months)",
    y = "RVFV incidence in cows"
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "transparent", colour = NA),
    plot.background = element_rect(fill = "transparent", colour = NA),
    text = element_text(size = 35),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", linewidth = 1)
  )

plot(results1$vector_inf)
sum(results$vector_inf)
sum(results$milk_inf)
sum(results$vector_cow_inf)
